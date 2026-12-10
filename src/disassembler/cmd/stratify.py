"""stratify: choose a cohort from a discovery output.

Reads a kmindex JSON (one merged file, or shard files), a LexicMap table, or any table with an
accession column, recognised by content, and writes an accession list. With `--bin LO:HI:N`
(repeatable) it samples N accessions per score bin; with no bins every accession passes
through, which is also how a discovery output becomes a list that can be split across jobs.

Bins are half-open `[LO, HI)` in the score column's own units (kmindex scores run 0 to 1,
LexicMap's `qcovGnm` 0 to 100), except that a bin reaching the highest score present includes
it. No backfill: a bin short on candidates contributes what it has.

For a LexicMap table, `--filtered-table` also writes the HSP rows of the chosen accessions, so
one subset can be given to both `tile` and `walk`.
"""

from __future__ import annotations

import argparse
import sys
import time

from disassembler import __version__
from disassembler import helptext
from disassembler import inputs
from disassembler import outputs
from disassembler import summary as summary_io
from disassembler.textio import rereadable

OPTIONAL = {"filtered_table": ("filtered", "tsv")}


def stratified_sample(items, k):
    """`k` items evenly spaced through `items`, which is sorted by score. Repeatable."""
    if k <= 0:
        return []
    if len(items) <= k:
        return items
    step = len(items) / k
    return [items[int(i * step)] for i in range(k)]


def parse_bin_spec(s: str):
    """Parse `LO:HI:N` into `(lo, hi, n)`. Raises ValueError naming the spec."""
    parts = s.split(":")
    if len(parts) != 3:
        raise ValueError(f"--bin '{s}' must be LO:HI:N (three colon-separated fields)")
    try:
        lo, hi, n = float(parts[0]), float(parts[1]), int(parts[2])
    except ValueError as e:
        raise ValueError(f"--bin '{s}': could not parse as LO:HI:N ({e})")
    if not (lo < hi):
        raise ValueError(f"--bin '{s}': LO ({lo}) must be strictly less than HI ({hi})")
    if n < 0:
        raise ValueError(f"--bin '{s}': N ({n}) must be non-negative")
    return (lo, hi, n)


def in_bin(score: float, lo: float, hi: float, top: float) -> bool:
    """`[lo, hi)`, or `[lo, hi]` when `hi` is `top`, the highest score present."""
    return lo <= score < hi or (hi == top and score == top)


def bin_label(lo: float, hi: float, top: float = None) -> str:
    return f"[{lo}, {hi}]" if hi == top else f"[{lo}, {hi})"


def assert_bins_disjoint(bins, top: float = None) -> None:
    """Raise ValueError if two bins overlap. With `top`, a bin ending there is closed, so it
    also overlaps one starting there."""
    ordered = sorted(bins, key=lambda b: b[0])
    for (a_lo, a_hi, _), (b_lo, b_hi, _) in zip(ordered, ordered[1:]):
        if b_lo < a_hi or (a_hi == top and b_lo == top):
            raise ValueError(
                f"--bin ranges overlap: {bin_label(a_lo, a_hi, top)} and "
                f"{bin_label(b_lo, b_hi, top)}. Run stratify once per disjoint set if the "
                f"same accession may be drawn twice.")


def sample_bins(scores: dict, bins, top: float):
    """`(picks, per_bin)`: `picks` is `[(accession, score)]`, highest score first, ties by
    accession; `per_bin` holds each bin's counts."""
    picks, per_bin = [], []
    for lo, hi, n in bins:
        in_range = sorted(((a, s) for a, s in scores.items() if in_bin(s, lo, hi, top)),
                          key=lambda x: (-x[1], x[0]))
        selected = stratified_sample(in_range, n)
        per_bin.append({"lo": lo, "hi": hi, "requested": n, "available": len(in_range),
                        "selected": len(selected)})
        picks.extend(selected)
    picks.sort(key=lambda x: (-x[1], x[0]))
    return picks, per_bin


def add_parser(subparsers: argparse._SubParsersAction) -> None:
    p = subparsers.add_parser(
        "stratify", tool="stratify",
        help="Choose a cohort from a kmindex or LexicMap result",
        description=(
            "Write an accession list from a discovery output: a kmindex JSON (merged, or "
            "shard files), a LexicMap table, or any tab-separated table with an accession "
            "column. The input is recognised by its content. With --bin, sample per score "
            "bin; without, pass every accession through."
        ),
    )
    g = p.add_argument_group("input")
    outputs.add_input_flag(
        g, action="append",
        help="The discovery output, plain or gzipped; '-' reads stdin. Repeat it, or give a "
             "directory, for kmindex shard files")
    g.add_argument("--target", default=None, metavar="<NAME>",
                   help="Keep one kmindex query record, or one LexicMap query [default: all "
                        "of them, with each accession's best score]")

    g = p.add_argument_group("output")
    outputs.add_output_flag(g, help="The accession list, one per line")
    outputs.add_no_summary(g)
    outputs.add_allow_empty(g, "the accession list")
    g = p.add_argument_group(description=helptext.ON_REQUEST_ONE)
    outputs.add_optional_output(
        g, "--filtered-table", OPTIONAL["filtered_table"],
        help="For a LexicMap table: its header and the rows of the chosen accessions, which "
             "tile and walk both read. The input is read twice, so it cannot be stdin")

    g = p.add_argument_group("selection")
    g.add_argument("--bin", "--score-bin", action="append", dest="bins", default=[],
                   metavar="<LO:HI:N>",
                   help="Sample up to N accessions whose score is in [LO, HI), in the score "
                        "column's own units (0 to 1 for kmindex, 0 to 100 for qcovGnm); a "
                        "bin that reaches the highest score present includes it. "
                        "Repeatable; bins may not overlap, and a short bin is not topped up")
    g.add_argument("--column", default=None, metavar="<NAME>",
                   help="The column to bin on [default: the kmindex score, or qcovGnm for a "
                        "LexicMap table]. A table with only an accession column needs this "
                        "when bins are given")
    p.set_defaults(func=run)


def run(args) -> int:
    started = time.time()
    try:
        bins = [parse_bin_spec(b) for b in args.bins]
        assert_bins_disjoint(bins)
        paths = outputs.resolve(args.output, {"filtered_table": args.filtered_table},
                                OPTIONAL, inputs=args.input, summary=not args.no_summary)
    except ValueError as e:
        return outputs.usage_error("stratify", e)

    settings = {"bins": [{"lo": lo, "hi": hi, "n": n} for lo, hi, n in bins],
                "column": args.column, "target": args.target}

    def summarise(status, code, cohort=None, per_bin=(), picks=(), top=None, low=None,
                  error=None):
        requested = sum(b["requested"] for b in per_bin)
        n_avail = len(cohort.accessions) if cohort else 0
        summary_io.write(
            paths["summary"],
            tool=summary_io.tool("stratify", __version__),
            inputs={"references": None,
                    "source": summary_io.source(
                        "stdin" if args.input == ["-"] else "file",
                        ", ".join(args.input), n_avail),
                    "format": cohort.kind if cohort else None,
                    "records": cohort.targets if cohort else []},
            settings=dict(settings, column=cohort.column if cohort else args.column),
            run=summary_io.run_block(status, started, time.time() - started, n_avail,
                                     len(picks), exit_code=code, error=error),
            discards={"bins": {"underfilled": sum(1 for b in per_bin
                                                  if b["selected"] < b["requested"])},
                      "accessions": {"not_selected": n_avail - len(picks)},
                      "input": dict(cohort.counts) if cohort else {}},
            cohort={"available": n_avail, "selected": len(picks), "requested": requested,
                    "score_min": low, "score_max": top, "bins": list(per_bin)},
        )

    def fail(msg, code=outputs.EX_FAIL, **kw):
        helptext.fail("stratify", msg, code)
        try:
            summarise("failed", code, error=helptext.describe(msg), **kw)
        except OSError:
            pass
        return code

    try:
        cohort = inputs.read(args.input, column=args.column, target=args.target)
    except (OSError, ValueError) as e:
        return fail(e)
    print(f"[stratify] {inputs.describe(cohort)}", flush=True)
    for note in cohort.notes:
        print(f"[warn] {note}.", file=sys.stderr)
    if len(cohort.targets) > 1 and args.target is None:
        print("[warn] --target <NAME> keeps one of them.", file=sys.stderr)

    if paths["filtered_table"] is not None:
        if cohort.kind != inputs.LEXICMAP_TABLE:
            return fail(f"--filtered-table needs a LexicMap table; the input is a "
                        f"{inputs.LABEL[cohort.kind]}", outputs.EX_USAGE, cohort=cohort)
        if not rereadable(args.input[0]):
            what = "stdin" if args.input == ["-"] else f"a pipe ({args.input[0]})"
            return fail(f"--filtered-table reads the table a second time, so the input "
                        f"cannot be {what}", outputs.EX_USAGE, cohort=cohort)

    scores, per_bin, top, low = cohort.scores, [], None, None
    if scores:
        top, low = max(scores.values()), min(scores.values())
        print(f"[stratify] {cohort.column}: {low:g} to {top:g}", flush=True)
    if bins:
        if scores is None:
            return fail(f"--bin needs a score, and this {inputs.LABEL[cohort.kind]} has no "
                        f"score column chosen. Name one with --column.", outputs.EX_USAGE,
                        cohort=cohort)
        try:
            assert_bins_disjoint(bins, top)
        except ValueError as e:
            return fail(e, outputs.EX_USAGE, cohort=cohort)
        picks, per_bin = sample_bins(scores, bins, top)
        chosen = [a for a, _ in picks]
        for b in per_bin:
            print(f"  {bin_label(b['lo'], b['hi'], top):>16}: {b['selected']:,} of "
                  f"{b['requested']:,} requested ({b['available']:,} available)")
        if scores and not chosen and all(hi <= low or lo > top for lo, hi, _ in bins):
            print(f"[warn] no bin overlaps the scores present ({cohort.column}: {low:g} to "
                  f"{top:g}). Bins are in the column's own units.", file=sys.stderr)
    elif scores is not None:
        chosen = inputs.by_score(scores)
    else:
        chosen = list(cohort.accessions)

    staged = outputs.Staged()
    try:
        with staged.open(paths["primary"]) as f:
            f.write("".join(f"{a}\n" for a in chosen))
        if paths["filtered_table"] is not None:
            with staged.open(paths["filtered_table"]) as f:
                n_rows = inputs.filter_lexicmap(args.input[0], set(chosen), f, args.target)
            print(f"[stratify] {n_rows:,} table rows of the chosen accessions -> "
                  f"{paths['filtered_table']}")
        staged.commit(remove=outputs.stale(paths["primary"], paths, OPTIONAL))
    except (OSError, ValueError) as e:
        staged.abort()
        return fail(f"cannot write the outputs: {helptext.describe(e)}", cohort=cohort)

    print(f"[✓] stratify: {len(chosen):,} of {len(cohort.accessions):,} accessions -> "
          f"{paths['primary']}")
    code = outputs.empty_verdict("stratify", len(chosen), args.allow_empty,
                                 "the accession list")
    summarise("ok" if code == outputs.EX_OK else "failed", code, cohort, per_bin, chosen,
              top, low, error=None if code == outputs.EX_OK else "no accession was selected")
    return code
