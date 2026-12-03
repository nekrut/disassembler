#!/usr/bin/env python3
"""Strip the volatile fields of a summary, or of a walker accession table, so two runs of the
same work compare byte for byte.

`docs/summaries.md` promises that a summary is diffable once the fields that cannot be
reproduced are masked. This is that mask, used by `bench/check_golden.sh` to gate summaries
and accession tables and usable by hand to diff two runs:

    python3 bench/mask_summary.py a.summary.json > a.masked
    python3 bench/mask_summary.py b.summary.json > b.masked
    diff a.masked b.masked

    python3 bench/mask_summary.py --table a.accessions.tsv > a.masked

Masked in a summary, and why:

  run.started, run.wall_seconds, run.stage_seconds   a clock
  tool.external[].path, tool.version, tool.disassembler
                                                     the machine, and the version under test
  inputs.source.id, inputs.source.kind               a cache or file path on this machine,
                                                     and whether the unitigs came from a
                                                     warm cache, which is a property of the
                                                     runner and not of the walk

Masked in an accession table:

  source, etag                                       the same runner property per accession.
                                                     A warm cache has no HTTP response behind
                                                     it, so `etag` is empty there and filled
                                                     on a cold run; both columns become the
                                                     placeholder whatever they held, so the
                                                     two forms compare equal

The table's `revalidated` column is deliberately NOT masked. It is filled only under
`--revalidate`, and its `replaced` value means the bucket served different bytes than the
cache held. That is a fact about the data, not about the runner, and it is exactly what a
gate should refuse to let pass silently.

The table's `bytes` and `sha256` columns and the summary's `inputs.objects` are deliberately
NOT masked either. They are the same on every ingest path (a cache file is byte-identical to
the S3 object), and gating them makes the golden run detect an upstream regeneration of a
gated accession: the Logan objects are unversioned and mutable, and a changed digest under an
unchanged URL is exactly the failure this gate should be able to see.

Everything else is gated, including every count, every hash and every setting. Nothing is
reordered: the writers emit a fixed key and column order and that order is part of what is
checked.
"""

import json
import sys

PLACEHOLDER = "<masked>"
TABLE_COLUMNS = ("source", "etag")


def mask(doc):
    tool = doc.get("tool")
    if isinstance(tool, dict):
        for key in ("version", "disassembler"):
            if key in tool:
                tool[key] = PLACEHOLDER
        for ext in tool.get("external") or []:
            if isinstance(ext, dict) and "path" in ext:
                ext["path"] = PLACEHOLDER
    source = (doc.get("inputs") or {}).get("source")
    if isinstance(source, dict):
        for key in ("id", "kind"):
            if key in source:
                source[key] = PLACEHOLDER
    run = doc.get("run")
    if isinstance(run, dict):
        for key in ("started", "wall_seconds", "stage_seconds"):
            if key in run:
                run[key] = PLACEHOLDER
    return doc


def mask_table(lines):
    """The table's lines with the volatile columns replaced. Raises ValueError when the
    header names none of them, which means this is not a walker accession table."""
    header = lines[0].rstrip("\n").split("\t") if lines else []
    at = [header.index(c) for c in TABLE_COLUMNS if c in header]
    if len(at) != len(TABLE_COLUMNS):
        raise ValueError(f"no {' and '.join(TABLE_COLUMNS)} columns in the header")
    out = [lines[0]]
    for line in lines[1:]:
        cells = line.rstrip("\n").split("\t")
        for i in at:
            if i < len(cells):
                cells[i] = PLACEHOLDER
        out.append("\t".join(cells) + "\n")
    return out


def main() -> int:
    args = sys.argv[1:]
    table = args[:1] == ["--table"]
    if table:
        args = args[1:]
    if len(args) != 1:
        print("usage: mask_summary.py [--table] <summary.json | accessions.tsv>",
              file=sys.stderr)
        return 2
    try:
        with open(args[0], encoding="utf-8") as fh:
            if table:
                sys.stdout.writelines(mask_table(fh.readlines()))
                return 0
            doc = json.load(fh)
    except (OSError, ValueError) as e:
        print(f"mask_summary: {args[0]}: {e}", file=sys.stderr)
        return 1
    json.dump(mask(doc), sys.stdout, indent=2, sort_keys=False)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
