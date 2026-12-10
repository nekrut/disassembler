"""merge: collapse the alignments of several `tile` or `walk` runs into one.

Each run collapses its own rows, so the default outputs of a cohort run in pieces cannot be
concatenated: a haplotype appears once per run that saw it, with that run's count and id.
This reads the alignments, collapsed or not (`--no-merge` leaves a run's uncollapsed), and
collapses their rows together by the engines' own rule: a haplotype is a row plus its trusted
indels, most common first, ties in the order first seen. See docs/merge.md.

Given the uncollapsed alignments of a cohort's pieces in the cohort's order, the result is
byte for byte what one run over the whole cohort writes.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import re
import sys
import time
from collections import Counter

from disassembler import __version__
from disassembler import alignment
from disassembler import helptext
from disassembler import outputs
from disassembler import summary as summary_io
from disassembler.textio import open_input, rereadable

OPTIONAL = {"accession_table": ("accessions", "tsv")}
TABLE_HEADER = "accession\tinput\thaplotype_id\n"

PER_ACCESSION, COLLAPSED = "per_accession", "collapsed"
WRITTEN_BY = "an alignment written by tile, walk or merge"


class Refused(ValueError):
    """An input that cannot be merged. Exit 1."""


class NotGiven(ValueError):
    """Something asked for that the inputs cannot give. Exit 2."""


def warn(msg: str) -> None:
    print(f"[warn] {msg}.", file=sys.stderr)


def label(path) -> str:
    return "standard input" if str(path) == "-" else str(path)


def origin(given: list) -> str:
    """The inputs as one bounded string, however many there are."""
    first = label(given[0])
    return first if len(given) == 1 else f"{first} and {len(given) - 1} more"


@contextlib.contextmanager
def reading(path):
    """`open_input`, with whatever goes wrong while reading said in one line naming the input."""
    name = label(path)
    try:
        with open_input(path) as fh:
            yield fh
    except (Refused, NotGiven):
        raise
    except UnicodeDecodeError:
        raise Refused(f"{name}: not text, so not {WRITTEN_BY}") from None
    except ValueError as e:
        raise Refused(str(e) if name in str(e) else f"{name}: {e}") from None


def read_reference(name: str, recs) -> tuple:
    """The reference row an alignment opens with: `(Reference, its sequence)`."""
    first = next(recs, None)
    if first is None:
        raise Refused(f"{name}: empty, so not {WRITTEN_BY}")
    header, seq = first
    ref = alignment.parse_reference(header)
    if ref is None:
        hint = ""
        if re.search(r"/\d+-\d+$", header):
            hint = " (it looks like an A2M)"
        elif " flag=" in header:
            hint = " (it looks like the rows --flagged writes)"
        raise Refused(f"{name}: does not open with a reference row, so it is not "
                      f"{WRITTEN_BY}{hint}")
    if ref.length != len(seq):
        raise Refused(f"{name}: the reference row says len={ref.length} and holds "
                      f"{len(seq):,} bases; the file has been cut short or edited")
    if ref.sieved is not None and ref.sieved[0] < ref.sieved[1]:
        kept, read = ref.sieved
        raise Refused(f"{name}: a sieve has thinned it ({kept:,} of {read:,} rows kept), and "
                      f"the rows it dropped took their counts with them. Merge the "
                      f"alignments as they were written, then sieve the result")
    return ref, seq


class Collapse:
    """The rows of every input read so far, collapsed."""

    def __init__(self):
        self.ref = None         # (id, sequence, the input it was first read from)
        self.haps = Counter()   # (row, trusted indel notations) -> accessions
        self.first_seen = {}    # the same key -> order of first appearance
        self.seen = {}          # accession -> index of its input
        self.names = []         # per input read: its label,
        self.kinds = []         # its kind,
        self.prints = []        # a fingerprint of its own collapse (None when empty),
        self.totals = []        # and the accessions it counts
        self.partial = 0        # clean-partial rows passed over

    def check_reference(self, name: str, ref, seq: str) -> None:
        if self.ref is None:
            self.ref = (ref.id, seq, name)
            return
        rid, rseq, first = self.ref
        if (ref.id, seq) != (rid, rseq):
            def say(i, s):
                return f"{i} ({len(s):,} nt, sha256 {summary_io.seq_sha256(s)[:12]})"
            raise Refused(f"{name} is on the reference {say(ref.id, seq)} and {first} on "
                          f"{say(rid, rseq)}; rows on different references share no grid")

    def read(self, path, fh, table=None) -> None:
        """Add one alignment. `table`, when given, receives a line per accession with a
        provisional id (`alignment.rewrite_ids`)."""
        name, index = label(path), len(self.names)
        recs = alignment.records(fh)
        ref, ref_seq = read_reference(name, recs)
        self.check_reference(name, ref, ref_seq)
        kind = PER_ACCESSION if ref.count is None else COLLAPSED
        if table is not None and kind == COLLAPSED:
            raise NotGiven(table_needs(name))

        def bad(n, header, why):
            return Refused(f"{name}: record {n} ({header[:60]}) {why}")

        own = Counter()
        for n, (header, row) in enumerate(recs, 2):
            if alignment.parse_reference(header) is not None:
                raise bad(n, header, "is a second reference row: alignments were "
                                     "concatenated. Give them as separate inputs")
            if len(row) != ref.length:
                raise bad(n, header, f"is {len(row):,} long and the reference "
                                     f"{ref.length:,}, so it is not on this grid")
            if kind == COLLAPSED:
                parsed = alignment.parse_haplotype(header)
                if parsed is None or parsed[0] < 1:
                    raise bad(n, header, "is not a haplotype row with a count, though the "
                                         "reference row carries one")
                count, indels = parsed
                if (row, indels) in own:
                    raise bad(n, header, f"repeats a haplotype of the same file, which is "
                                         f"then not {WRITTEN_BY}")
                acc = None
            else:
                parsed = alignment.parse_accession(header)
                if parsed is None or parsed[1] not in (alignment.FULL_LENGTH,
                                                       alignment.PARTIAL):
                    raise bad(n, header, "is not a clean accession's row, though the "
                                         "reference row carries no count")
                acc, status, indels = parsed
                if status == alignment.PARTIAL:
                    self.partial += 1
                    continue
                if acc in self.seen:
                    was = self.seen[acc]
                    where = "twice" if was == index else f"and in {self.names[was]}"
                    raise Refused(f"{name}: {acc} is here {where}; an accession counts once")
                self.seen[acc] = index
                count = 1
            key = (row, indels)
            own[key] += count
            self.haps[key] += count
            order = self.first_seen.setdefault(key, len(self.first_seen))
            if table is not None:
                cells = (c.replace("\t", " ") for c in (acc, str(path)))
                table.write("\t".join(cells) + f"\t#{order}\n")

        total = sum(own.values())
        if kind == COLLAPSED and total != ref.count:
            raise Refused(f"{name}: its rows count {total:,} accession(s) and its reference "
                          f"row says {ref.count:,}; it has been sieved or cut short, and is "
                          f"merged only as it was written")
        self.names.append(name)
        self.kinds.append(kind)
        self.prints.append(hash(frozenset(own.items())) if own else None)
        self.totals.append(total)

    def both_forms(self) -> list:
        """`(collapsed input, per-accession input)` pairs that collapse to the same counts:
        probably one run given in both forms, and so counted twice."""
        per = {}
        for name, kind, fp in zip(self.names, self.kinds, self.prints):
            if kind == PER_ACCESSION and fp is not None:
                per.setdefault(fp, name)
        return [(name, per[fp]) for name, kind, fp in zip(self.names, self.kinds, self.prints)
                if kind == COLLAPSED and fp in per]


def table_needs(name: str) -> str:
    return (f"--accession-table needs every input uncollapsed; {name} is collapsed and does "
            f"not say which accessions it counts")


def own_run(path, ref_sha: str, n_ok: int) -> dict | None:
    """The `run` block of the summary beside an input, when that summary is the input's own:
    written by `walk`, `tile` or `merge`, on this reference, for this many accessions. An
    `errored` key is added when the summary counts accessions that errored.

    An alignment does not say what its run failed to finish; the summary beside it does, and
    a cohort run in pieces is otherwise merged short without a word.
    """
    if not rereadable(path):
        return None
    beside = outputs.summary_path(path)
    try:
        if not beside.is_file() or beside.stat().st_size > 4 << 20:
            return None
        s = json.loads(beside.read_text(encoding="utf-8"))
        run = dict(s["run"])
        ours = (s["tool"]["name"] in ("walk", "tile", "merge")
                and any(r["sha256"] == ref_sha for r in s["inputs"]["references"])
                and run["n_ok"] == n_ok and isinstance(run["exit_code"], int))
    except (OSError, ValueError, KeyError, TypeError):
        return None
    if not ours:
        return None
    errored = (s.get("discards") or {}).get("accessions", {}).get("error")
    if isinstance(errored, int) and errored > 0:
        run["errored"] = errored
    return run


def precheck(given: list, want_table: bool) -> None:
    """Read the first record of every file: a wrong one fails before any is read through.
    A pipe is left for the one read it allows."""
    probe = Collapse()
    for path in given:
        if not rereadable(path):
            continue
        with reading(path) as fh:
            ref, seq = read_reference(label(path), alignment.records(fh))
        probe.check_reference(label(path), ref, seq)
        if want_table and ref.count is not None:
            raise NotGiven(table_needs(label(path)))


def stale(paths: dict) -> list:
    """What an earlier run left at this run's derived names. A table there is removed only
    when it is one of ours: `tile` and `walk` derive the same name for theirs."""
    gone = outputs.stale(paths["primary"], paths, {})
    if paths["accession_table"] is None:
        derived = outputs.derive(paths["primary"], *OPTIONAL["accession_table"])
        try:
            with open(derived, encoding="utf-8", errors="replace") as f:
                if f.readline() == TABLE_HEADER:
                    gone.append(derived)
        except OSError:
            pass
    return outputs.not_inputs(paths, gone)


def add_parser(subparsers: argparse._SubParsersAction) -> None:
    p = subparsers.add_parser(
        "merge", tool="merge",
        help="Merge the alignments of several walk or tile runs into one",
        description=(
            "Collapse the alignments of several walk or tile runs together: the reference "
            "row, then each distinct clean row with the number of accessions carrying it "
            "across every input. An input is the alignment a run wrote, collapsed or left "
            "uncollapsed with --no-merge; which one is recognised by its content."
        ),
    )
    g = p.add_argument_group("input")
    outputs.add_input_flag(
        g, nargs="+", action="extend",
        help="An alignment written by walk, tile or merge, plain or gzipped; '-' reads "
             "stdin. Repeat it, or give several after one flag; they are read in the order "
             "given, which decides the order of haplotypes with equal counts")

    g = p.add_argument_group("output")
    outputs.add_output_flag(g, help=helptext.SHARED["--output"])
    outputs.add_no_summary(g)
    outputs.add_allow_empty(g, "the alignment")
    g = p.add_argument_group(description=helptext.ON_REQUEST_ONE)
    outputs.add_optional_output(
        g, "--accession-table", OPTIONAL["accession_table"],
        help="One line per accession in the alignment: the input it came from and the "
             "haplotype it joined. Every input must be uncollapsed")
    p.set_defaults(func=run)


def run(args) -> int:
    started = time.time()
    given = list(args.input)
    try:
        if given.count("-") > 1:
            raise outputs.UsageError("'-' is standard input, which can be read once")
        real = Counter(os.path.realpath(p) for p in given if p != "-")
        twice = next((p for p in given if p != "-" and real[os.path.realpath(p)] > 1), None)
        if twice is not None:
            raise outputs.UsageError(f"{twice} is given twice, and would be counted twice")
        paths = outputs.resolve(args.output, {"accession_table": args.accession_table},
                                OPTIONAL, inputs=given, summary=not args.no_summary)
    except outputs.UsageError as e:
        return outputs.usage_error("merge", e)

    # Filled in once the inputs are read: what the summaries beside them and their own
    # counts say about how they came to be.
    noted = {"with_summary": 0, "nonzero_exit": 0, "both_forms": 0}

    def summarise(status, code, c=None, cohort=None, error=None):
        ref = c.ref if c else None
        n_ok = cohort["clean"] if cohort else 0
        n_read = n_ok + (c.partial if c else 0)
        # About yield, as in `walk` and `tile`: --allow-empty changes the exit code only.
        status = status or summary_io.status_of(n_read, n_ok)
        kinds = Counter(c.kinds) if c else {}
        summary_io.write(
            paths["summary"],
            tool=summary_io.tool("merge", __version__),
            inputs={
                "references": [{"id": ref[0], "length": len(ref[1]),
                                "sha256": summary_io.seq_sha256(ref[1])}] if ref else None,
                "source": summary_io.source("stdin" if given == ["-"] else "file",
                                            origin(given), n_read),
                "alignments": {"n": sum(kinds.values()),
                               "per_accession": kinds.get(PER_ACCESSION, 0),
                               "collapsed": kinds.get(COLLAPSED, 0), **noted},
            },
            settings={},
            run=summary_io.run_block(status, started, time.time() - started, n_read, n_ok,
                                     exit_code=code, error=error),
            discards={"accessions": {"clean_partial": c.partial if c else 0}},
            cohort=cohort,
        )

    def fail(msg, code=outputs.EX_FAIL, c=None):
        helptext.fail("merge", msg, code)
        try:
            summarise("failed", code, c, error=helptext.describe(msg))
        except OSError:
            pass
        return code

    staged = outputs.Staged()
    c, table = Collapse(), None
    try:
        precheck(given, paths["accession_table"] is not None)
        if paths["accession_table"] is not None:
            table = staged.open(paths["accession_table"])
            table.write(TABLE_HEADER)
        for path in given:
            with reading(path) as fh:
                c.read(path, fh, table)
        if table is not None:
            table.close()

        ref_id, ref_seq, _first = c.ref
        ranked = c.haps.most_common()
        total = sum(count for _key, count in ranked)
        with staged.open(paths["primary"]) as f:
            alignment.write_collapsed(f, ref_id, len(ref_seq), ref_seq, ranked, total)
        if table is not None:
            alignment.rewrite_ids(
                staged.part(paths["accession_table"]),
                {f"#{c.first_seen[key]}": alignment.haplotype_id(rank)
                 for rank, (key, _count) in enumerate(ranked, 1)})
        staged.commit(remove=stale(paths))
    except (OSError, ValueError) as e:
        if table is not None:
            table.close()
        staged.abort()
        return fail(e, outputs.EX_USAGE if isinstance(e, NotGiven) else outputs.EX_FAIL, c)

    kinds = Counter(c.kinds)
    print(f"[merge] {len(c.kinds):,} alignment(s) on {ref_id} ({len(ref_seq):,} nt): "
          f"{kinds.get(PER_ACCESSION, 0):,} per-accession, {kinds.get(COLLAPSED, 0):,} "
          f"collapsed", flush=True)
    if c.partial:
        print(f"[merge] {c.partial:,} clean-partial row(s) passed over: only full-length "
              f"rows are collapsed")
    pairs = c.both_forms()
    noted["both_forms"] = len(pairs)
    for collapsed, per in pairs[:3]:
        warn(f"{collapsed} (collapsed) and {per} (per-accession) hold the same "
                      f"haplotypes with the same counts. If they are one run in two forms, "
                      f"it has been counted twice")
    if len(pairs) > 3:
        warn(f"and {len(pairs) - 3:,} more such pair(s)")

    ref_sha, unfinished = summary_io.seq_sha256(ref_seq), []
    for path, name, n in zip(given, c.names, c.totals):
        run_ = own_run(path, ref_sha, n)
        if run_ is None:
            continue
        noted["with_summary"] += 1
        if run_["exit_code"] != 0:
            unfinished.append((name, run_))
    noted["nonzero_exit"] = len(unfinished)
    for name, run_ in unfinished[:3]:
        why = (f"{run_['errored']:,} accession(s) errored" if "errored" in run_
               else run_.get("error") or f"status {run_.get('status')}")
        warn(f"{name} is from a run that exited {run_['exit_code']} ({why}, by the summary "
             f"beside it). What that run did not finish is not in the merged alignment")
    if len(unfinished) > 3:
        warn(f"and {len(unfinished) - 3:,} more input(s) from runs that did not exit 0")

    wildtype = c.haps.get((ref_seq, ()), 0)
    cohort = {
        "clean": total,
        "clean_unique_haplotypes": len(ranked),
        "clean_with_indels": sum(count for (_row, indels), count in ranked if indels),
        "wildtype_count": wildtype,
        "wildtype_fraction": round(wildtype / total, 6) if total > 0 else 0,
        "shannon_entropy_bits": round(
            alignment.shannon_bits([count for _key, count in ranked]), 4),
    }
    print(f"[✓] merge: {total:,} accession(s) as {len(ranked):,} haplotype(s) -> "
          f"{paths['primary']}")
    if paths["accession_table"] is not None:
        print(f"[✓] merge: accession table -> {paths['accession_table']}")
    code = outputs.empty_verdict("merge", total, args.allow_empty,
                                 "the alignment (no clean row in any input)")
    summarise(None, code, c, cohort,
              error=None if code == outputs.EX_OK else "no clean row in any input")
    return code
