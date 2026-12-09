"""Top-level `disassembler` argparse dispatcher.

Each subcommand module under `disassembler.cmd` exposes two callables:

    def add_parser(subparsers) -> None
    def run(args) -> int

`add_parser` attaches the subcommand's own argparse to the parent's `subparsers`
and calls `set_defaults(func=run)`. `run` returns the process exit code.

There is no orchestration here: a workflow, or the recipes in the README, chain the tools.
"""

from __future__ import annotations

import argparse
import sys
from typing import Sequence

from disassembler import helptext
from disassembler.cmd import (
    merge,
    tiler,
    sieve,
    stratify,
    walker,
)

# Order controls `--help` presentation.
_TOOLS = [stratify, walker, tiler, merge, sieve]

# Subcommand names from 0.1.x, mapped to what they are called now. See `main`.
_RENAMED = {"walker": "walk", "lexicmap": "tile"}

# Subcommands removed in 0.2.0, and what to run instead.
_REMOVED = {
    "reconstruct": "run `walk`, then `sieve` if wanted; `walk` writes the alignment itself",
    "from-kmindex": "run `stratify` on the kmindex result, then `walk`",
    "from-lexicmap": "run `tile` on the LexicMap table, then `sieve` if wanted",
    "harvest": "`stratify` and `walk` read a kmindex result directly",
    "fetch": "run `walk --fetch-only`",
    "msa": "`walk` and `tile` write the alignment themselves; build a tree from it with a "
           "tool of your choice",
}


def build_parser() -> argparse.ArgumentParser:
    p = helptext.Parser(
        prog="disassembler",
        description="Reconstruct coding haplotypes from planetary sequence indexes.",
        epilog="Run 'disassembler <COMMAND> --help' for a command's options.",
    )
    sub = p.add_subparsers(dest="cmd", required=True, metavar="<COMMAND>")
    for mod in _TOOLS:
        mod.add_parser(sub)
    return p


def main(argv: Sequence[str] | None = None) -> int:
    # Progress lines carry a U+2713 check mark. With PYTHONIOENCODING=ascii or a legacy
    # single-byte locale that print raised UnicodeEncodeError after the work was done and
    # before it was published, and the run exited 1 having thrown it away.
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="backslashreplace")
        except (AttributeError, ValueError):
            pass

    if argv is None:
        argv = sys.argv[1:]
    argv = list(argv)

    # 0.1.x named two subcommands after things rather than actions, and one of those
    # things (`lexicmap`) is somebody else's program. The old names still run, with a
    # notice on stderr, and are kept out of `--help`.
    if argv and argv[0] in _RENAMED:
        new = _RENAMED[argv[0]]
        print(f"disassembler: `{argv[0]}` is now `{new}`; the old name still works but "
              f"will be removed in a later release.", file=sys.stderr)
        argv[0] = new

    if argv and argv[0] in _REMOVED:
        print(f"disassembler: error: `{argv[0]}` was removed in 0.2.0: "
              f"{_REMOVED[argv[0]]}.", file=sys.stderr)
        return 2

    # `walk` hands its arguments to the walker binary, which parses them itself.
    if argv and argv[0] == "walk":
        from disassembler.cmd import walker as walker_mod
        ns = argparse.Namespace(passthrough=argv[1:])
        rc = walker_mod.run(ns)
        return int(rc) if rc is not None else 0

    parser = build_parser()
    args = parser.parse_args(argv)
    rc = args.func(args)
    return int(rc) if rc is not None else 0


if __name__ == "__main__":
    sys.exit(main())
