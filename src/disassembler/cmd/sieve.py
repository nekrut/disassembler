"""sieve: thin near-duplicate sequences with the k-mer diversity sieve.

Wraps `l1_pipeline_serial` from kmer-diversity-sieve at gene-scale settings (tau 0.005,
sketch 256; the binary's own defaults target whole-genome archives). See docs/sieve.md.

It thins and does nothing else: no length or gap gate unless asked for, and no reference. A
leading reference row, as `tile` and `walk` write it, is passed through and never absorbs a
real row; when rows were dropped its header says how many (`alignment.sieved_header`). Their
wild-type row is sieved like any other and written whether or not it is promoted.

Novelty is judged across the whole input and exact duplicates are dropped first. Both are the
wrapper's choice, not the binary's default: `--month-partition` and `--no-dedup` hand each
back.
"""

from __future__ import annotations

import argparse
import collections
import re
import shutil
import signal
import string
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from disassembler import __version__
from disassembler import alignment
from disassembler import helptext
from disassembler import outputs
from disassembler import summary as summary_io
from disassembler.alignment import is_reference_row, is_wildtype_row
from disassembler.outputs import EX_FAIL, EX_OK, EX_TOOL_NOT_FOUND
from disassembler.resolve import (not_found_message, resolve_sieve, sieve_version,
                                  sieve_version_error)
from disassembler.textio import open_text
from disassembler.validators import fraction, non_negative_int, positive_int

DEFAULT_THRESHOLD = 0.005
DEFAULT_SKETCH = 256

_COUNTERS = {
    "seen": r"seen \(input genomes\)",
    "duplicates": r"DUPLICATE \(exact\)",
    "failed_gates": r"LOW-QUAL \(partial\)",
    "no_kmers": r"skip\(no kmers\)",
    "admitted": r"admitted",
    "promoted": r"PROMOTED to L2",
}


# As the binary reads it: the field after the header's first `|`, when it opens with a date.
_MONTH = re.compile(r"[^|]*\|([0-9]{4})-([0-9]{2})")


def month_of(header: str):
    """The month the binary files a record under, as `YYYY-MM`, or None for an undated one."""
    m = _MONTH.match(header)
    return f"{m.group(1)}-{m.group(2)}" if m and 1 <= int(m.group(2)) <= 12 else None


def describe_rc(rc: int, what: str) -> tuple:
    """A `subprocess` return code as a shell-style status (128+N for signal N) and what to
    say about it."""
    if rc < 0:
        try:
            sig = signal.Signals(-rc).name
        except ValueError:
            sig = f"signal {-rc}"
        hint = (" (built with -march=native on another CPU? rebuild it here with "
                "`make serial`)" if -rc == signal.SIGILL else "")
        return 128 - rc, f"{what} was killed by {sig}{hint}"
    return rc, f"{what} exited {rc}"


def stage_input(src: Path, dst: Path, months=None, wildtype=None):
    """Copy `src` to `dst` as the plain FASTA the binary needs, minus a leading reference row.

    The binary shards its input by byte range, so it cannot read gzip or a pipe; this also
    drops a byte-order mark and whitespace inside sequence lines. Returns
    `(records written, records with no sequence, the reference row's lines or None)`.
    A `months` counter is given each written record's month (`month_of`), and a `wildtype`
    list the position in `dst` of each wild-type row.
    """
    n = n_empty = 0
    reference, in_ref, has_seq = None, False, True
    with open_text(src) as fin, open(dst, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                if n and not has_seq:
                    n_empty += 1
                if n == 0 and reference is None and is_reference_row(line):
                    reference, in_ref = [line.rstrip("\r\n") + "\n"], True
                    continue
                in_ref, has_seq = False, False
                if wildtype is not None and is_wildtype_row(line):
                    wildtype.append(n)
                n += 1
                if months is not None:
                    months[month_of(line)] += 1
                fout.write(line.rstrip("\r\n") + "\n")
            elif in_ref:
                reference.append(line.rstrip("\r\n") + "\n")
            elif n == 0:
                if line.strip():
                    raise ValueError(f"{src}: text before the first '>' header; not a FASTA")
            else:
                seq = "".join(line.split())
                if seq:
                    has_seq = True
                    fout.write(seq + "\n")
        if n and not has_seq:
            n_empty += 1
    return n, n_empty, reference


def _records(path):
    """`(header line, sequence)` of each record of a FASTA written here or by the binary."""
    header, seq = None, []
    with open(path, encoding="utf-8", newline="\n") as f:
        for line in f:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)
                header, seq = line.rstrip("\n"), []
            elif header is not None:
                seq.append(line.rstrip("\n"))
    if header is not None:
        yield header, "".join(seq)


# What the binary's `toupper` does to a sequence line.
_UPPER = str.maketrans(string.ascii_lowercase, string.ascii_uppercase)


def write_kept(staged, promoted, keep, fout) -> list:
    """Write the promoted records, and the staged ones at the positions in `keep`, to `fout`
    in input order. Returns the ids of the ones in `keep` the binary had not promoted.

    The binary emits what it read in the order it read it, sequences upper-cased on one line,
    so one walk down both files says which staged record each promoted one is. `promoted` is
    None when the binary wrote nothing.
    """
    restored = []
    emitted = _records(promoted) if promoted else iter(())
    pending = next(emitted, None)
    for i, (header, seq) in enumerate(_records(staged)):
        seq = seq.translate(_UPPER)
        if pending == (header, seq):
            pending = next(emitted, None)
        elif i in keep:
            restored.append(header[1:].split(None, 1)[0])
        else:
            continue
        fout.write(f"{header}\n{seq}\n" if seq else f"{header}\n")
    if pending is not None:
        raise ValueError(f"the sieve binary promoted a record that is not in its input, in "
                         f"this order: {pending[0][:80]}")
    return restored


def parse_report(text: str) -> dict:
    """The binary's counters, by name. A counter it did not print is absent."""
    found = {}
    for name, label in _COUNTERS.items():
        m = re.search(label + r"\s*:\s*(\d+)", text)
        if m:
            found[name] = int(m.group(1))
    return found


def sieve_run(input_fasta, output_fasta, *, threshold: float = DEFAULT_THRESHOLD,
              sketch: int = DEFAULT_SKETCH, min_len: int | None = None,
              max_gap_frac: float | None = None, month_partition: bool = False,
              dedup: bool = True, allow_empty: bool = False, summary: bool = True,
              sieve_bin: str | None = None) -> int:
    """Thin `input_fasta` into `output_fasta`. Returns the exit code."""
    started = time.time()
    resolved = resolve_sieve(sieve_bin)
    if not resolved:
        return helptext.fail("sieve", not_found_message("sieve", sieve_bin), EX_TOOL_NOT_FOUND)
    err = sieve_version_error(resolved)
    if err:
        return helptext.fail("sieve", err, EX_TOOL_NOT_FOUND)
    try:
        paths = outputs.resolve(output_fasta, {}, {}, inputs=[input_fasta], summary=summary)
    except outputs.UsageError as e:
        return outputs.usage_error("sieve", e)
    out, src = paths["primary"], Path(input_fasta)

    settings = {"threshold": threshold, "sketch": sketch, "min_len": min_len,
                "max_gap_frac": max_gap_frac, "month_partition": month_partition,
                "dedup": dedup}
    months = collections.Counter() if month_partition else None
    wildtype = []   # positions of wild-type rows among the staged records
    external = [{"name": "kmer-diversity-sieve",
                 "version": ".".join(map(str, sieve_version(resolved) or ())) or None,
                 "path": str(resolved)}]

    def summarise(status, code, counts, n_in, reference, error=None, restored=0):
        # Without --dedup the binary does not count copies: they are just not novel.
        dup = counts.get("duplicates", 0) if dedup else None
        promoted = counts.get("promoted", 0)
        dated = None if months is None else n_in - months[None]
        summary_io.write(
            paths["summary"],
            tool=summary_io.tool("sieve", __version__, external),
            inputs={"references": None, "source": summary_io.source("file", str(src), n_in)},
            settings=settings,
            run=summary_io.run_block(status, started, time.time() - started, n_in,
                                     promoted + restored, exit_code=code, error=error),
            discards={"records": {
                "exact_duplicates": dup,
                "failed_gates": counts.get("failed_gates", 0),
                "no_kmers": counts.get("no_kmers", 0),
                "not_promoted": max(0, counts.get("admitted", 0) - promoted)}},
            cohort={"n_in": n_in, "n_unique": None if dup is None else n_in - dup,
                    "n_promoted": promoted, "reference_row": reference is not None,
                    # A restored row keeps its place in `discards`: that is the sieve's verdict.
                    "wildtype_restored": restored if wildtype else None,
                    "dated": dated,
                    "months": None if months is None else len(months) - (None in months)},
        )

    def fail(msg, code=EX_FAIL, counts=None, n_in=0, reference=None):
        helptext.fail("sieve", msg)
        try:
            summarise("failed", code, counts or {}, n_in, reference, error=msg)
        except OSError:
            pass
        return code

    try:
        out.parent.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix=".sieve_", dir=out.parent))
    except OSError as e:
        return helptext.fail("sieve", f"cannot write to the output directory "
                                      f"{out.parent}: {e}")
    try:
        staged_in, staged_out = work / "in.fasta", work / "promoted.fasta"
        try:
            n_in, n_empty, reference = stage_input(src, staged_in, months, wildtype)
        except (OSError, ValueError) as e:
            return fail(helptext.describe(e))
        if n_empty:
            print(f"[sieve] {n_empty} record(s) have no sequence and cannot be promoted.",
                  flush=True)
        if reference is not None:
            print("[sieve] the first record is a reference row: passed through, not sieved.",
                  flush=True)
            ref = alignment.parse_reference(reference[0].rstrip("\n")[1:])
            if ref is not None and ref.count is None:
                print("[warn] the input is an uncollapsed alignment, one row per accession "
                      "(--no-merge or --per-accession). It has no tag=WT row, so a row equal "
                      "to the reference is thinned like any other, and what is left cannot "
                      "be merged. Merge first (disassembler merge), then sieve.",
                      file=sys.stderr)

        if months is not None and n_in:
            dated = n_in - months[None]
            if dated:
                print(f"[sieve] --month-partition: {dated} of {n_in} records carry a month, "
                      f"{len(months) - (None in months)} in all"
                      + (f"; the other {months[None]} share one bucket." if months[None]
                         else "."), flush=True)
            else:
                print("[warn] --month-partition: no header carries a month (name|YYYY-MM-DD), "
                      "so every record shares one bucket and nothing changes.",
                      file=sys.stderr)

        counts = {}
        if n_in:
            cmd = [resolved, "--input", str(staged_in),
                   "--min-len", str(min_len or 0),
                   "--max-n-frac", str(1.0 if max_gap_frac is None else max_gap_frac),
                   "--threshold", str(threshold), "--sketch", str(sketch),
                   *([] if month_partition else ["--no-month-partition"]),
                   *(["--dedup"] if dedup else []),
                   "--emit-by-record", "--output", str(staged_out)]
            print("[sieve] " + " ".join(cmd), flush=True)
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
            sys.stdout.write(proc.stdout)
            sys.stdout.flush()
            rc, why = describe_rc(proc.returncode, "the sieve binary")
            counts = parse_report(proc.stdout)
            if rc:
                return fail(why, rc, counts, n_in, reference)
        n_promoted = counts.get("promoted", 0)

        # A wild-type row is written either way, so its presence alone is a result.
        if not n_promoted and not wildtype and not allow_empty:
            # The previous output, if any, is left as it was.
            gated, short = counts.get("failed_gates", 0), counts.get("no_kmers", 0) + n_empty
            why = ("the input holds no records" if not n_in else
                   f"{gated} record(s) failed --min-len or --max-gap-frac and {short} are "
                   f"too short to sketch")
            return fail(f"nothing was promoted: {why}. Pass --allow-empty to accept an "
                        f"empty result.", EX_FAIL, counts, n_in, reference)

        # The rows first, since the reference row says how many of them were kept.
        restored, body = [], staged_out if n_promoted else None
        if wildtype:
            body = work / "kept.fasta"
            try:
                with open(body, "w", encoding="utf-8") as fkept:
                    restored = write_kept(staged_in, staged_out if n_promoted else None,
                                          set(wildtype), fkept)
            except ValueError as e:
                return fail(str(e), EX_FAIL, counts, n_in, reference)
        final = outputs.Staged()
        with final.open(out) as fout:
            if reference is not None:
                fout.write(alignment.sieved_header(reference[0], n_promoted + len(restored),
                                                   n_in))
                fout.writelines(reference[1:])
            if body is not None:
                with open(body, encoding="utf-8") as fin:
                    shutil.copyfileobj(fin, fout)
        final.commit(remove=outputs.stale(out, paths, {}))
    except OSError as e:
        return fail(f"cannot write {out}: {e}")
    finally:
        shutil.rmtree(work, ignore_errors=True)

    if restored:
        print(f"[sieve] the wild-type row ({', '.join(restored)}) was not promoted: kept "
              f"regardless.", flush=True)
    copies = f"{counts.get('duplicates', 0)} exact duplicates, " if dedup else ""
    kept = ", the wild-type row kept" if restored else ""
    print(f"[✓] sieve: {n_in} -> {n_promoted + len(restored)} records "
          f"({copies}{counts.get('failed_gates', 0)} failed a gate{kept}) -> {out}",
          flush=True)
    summarise("ok", EX_OK, counts, n_in, reference, restored=len(restored))
    return EX_OK


def add_parser(subparsers: argparse._SubParsersAction) -> None:
    p = subparsers.add_parser(
        "sieve", tool="sieve",
        help="Thin near-duplicate sequences with the k-mer diversity sieve",
        description=(
            "Thin a FASTA or an alignment to a diverse subset with kmer-diversity-sieve at "
            "gene-scale settings. Exact duplicates collapse to their first copy and "
            "near-duplicates to the first of each group, in input order. A leading reference "
            "row from tile or walk is passed through untouched, and their wild-type row "
            "(tag=WT) is always kept."
        ),
    )
    g = p.add_argument_group("input")
    outputs.add_input_flag(g, help="FASTA or alignment to thin, plain or gzipped")

    g = p.add_argument_group("output")
    outputs.add_output_flag(g, help="The thinned FASTA")
    outputs.add_no_summary(g)
    outputs.add_allow_empty(g, "the thinned set")

    g = p.add_argument_group("thinning")
    g.add_argument("--threshold", type=fraction, default=DEFAULT_THRESHOLD, metavar="<F>",
                   help="Keep a record when its MinHash distance to every record already "
                        "kept exceeds this [default: %(default)s]")
    g.add_argument("--sketch", type=positive_int, default=DEFAULT_SKETCH, metavar="<N>",
                   help="MinHash sketch size [default: %(default)s]")
    g.add_argument("--min-len", type=non_negative_int, default=None, metavar="<N>",
                   help="Drop records shorter than this many characters [default: off]")
    g.add_argument("--max-gap-frac", type=fraction, default=None, metavar="<F>",
                   help="Drop records whose share of characters other than A, C, G and T "
                        "(gaps and N included) exceeds this [default: off]")
    g.add_argument("--month-partition", action="store_true",
                   help="Judge novelty within each month instead of across the whole input. "
                        "The month is read from a header of the form name|YYYY-MM-DD; "
                        "records without one share a bucket")
    g.add_argument("--no-dedup", dest="dedup", action="store_false",
                   help="Do not drop exact duplicates before sieving. This changes the "
                        "result only with --month-partition, where a copy then survives in "
                        "each month it appears in")
    g.add_argument("--sieve-bin", default=None, metavar="<PATH>",
                   help="The l1_pipeline_serial executable [default: $DISASSEMBLER_SIEVE_BIN, "
                        "then PATH, then this checkout]")
    p.set_defaults(func=run)


def run(args) -> int:
    return sieve_run(args.input, args.output, threshold=args.threshold, sketch=args.sketch,
                     min_len=args.min_len, max_gap_frac=args.max_gap_frac,
                     month_partition=args.month_partition, dedup=args.dedup,
                     allow_empty=args.allow_empty, summary=not args.no_summary,
                     sieve_bin=args.sieve_bin)

