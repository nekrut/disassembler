"""walk: run the Rust `logan-walker` binary.

Arguments are forwarded to `logan-walker` as given. The walker's flags are not parsed a second
time here, so a default changed in the binary cannot be pinned to its old value by this layer.
The binary is told the name it was run under (`DISASSEMBLER_PROG`), which it uses in its help
and its errors. Handled here first:

- `--walker-bin PATH`, which the binary does not take, overrides where it is looked for:
  `--walker-bin`, then `$DISASSEMBLER_WALKER_BIN`, then PATH, then
  `walker/target/release/logan-walker` under the repo root.
- The accession input (`--input`; also `-i`, `-l`, `--accession-list`) is recognised by its
  content. A bare accession list goes to the binary untouched. A LexicMap table, a kmindex
  JSON (one file, several, or a directory of shard files) or a table with an `accession`
  column is read here, and the binary is handed the accessions through an inherited unnamed
  file, so nothing is left on disk.
- `--help` prints the binary's help with those two additions described in it, and `--version`
  prints both versions.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile

from disassembler import __version__
from disassembler import helptext
from disassembler import inputs
from disassembler.outputs import EX_TOOL_NOT_FOUND, EX_USAGE
from disassembler.resolve import resolve_walker, not_found_message, walker_version_error

INPUT_FLAGS = ("--input", "-i", "-l", "--accession-list")

# Read by the binary: what the list was resolved from, one path per line (`-` for standard
# input). It refuses to write an output over them and names them in its messages.
ORIGIN_ENV = "DISASSEMBLER_WALK_INPUT"


# Read by the binary: the name to show in its help and its errors.
PROG_ENV = "DISASSEMBLER_PROG"
PROG = "disassembler walk"


def add_parser(subparsers: argparse._SubParsersAction) -> None:
    # For the listing in `disassembler --help`; `cli.main` hands `walk` its arguments unparsed.
    subparsers.add_parser(
        "walk", tool="walk",
        help="Walk Logan unitigs into an alignment of coding haplotypes")


def _resolved_or_report(walker_bin: str | None) -> str | None:
    resolved = resolve_walker(walker_bin)
    if not resolved:
        helptext.fail("walk", not_found_message("walker", walker_bin), EX_TOOL_NOT_FOUND)
        return None
    # A binary that exists is not enough: an older walker has another command line.
    err = walker_version_error(resolved)
    if err:
        helptext.fail("walk", err, EX_TOOL_NOT_FOUND)
        return None
    return resolved


def with_walk_block(text: str) -> str:
    """The walker's help with this layer's additions at the end of its INPUT section."""
    block = "\n".join(helptext.walk_block())
    head, found, tail = text.partition("\nOUTPUT:\n")
    if not found:
        return f"{text.rstrip()}\n\n{block}\n"
    return f"{head}\n{block}\n\nOUTPUT:\n{tail}"


def _help(binary: str) -> int:
    r = subprocess.run([binary, "--help"], stdout=subprocess.PIPE, text=True,
                       env={**os.environ, PROG_ENV: PROG})
    sys.stdout.write(with_walk_block(r.stdout) if r.returncode == 0 else r.stdout)
    return r.returncode


def _version(binary: str) -> int:
    r = subprocess.run([binary, "--version"], stdout=subprocess.PIPE, text=True)
    print(f"{PROG} {__version__} ({r.stdout.strip()})")
    return r.returncode


def take_flag(argv: list, names) -> tuple:
    """`(values, rest, at)`: every value given to one of `names`, as `FLAG VALUE` or
    `--flag=VALUE`; `argv` without them; and where in `rest` the first one stood.
    Raises ValueError when a flag ends the line."""
    values, rest, at = [], [], None
    i = 0
    while i < len(argv):
        arg = argv[i]
        flag, eq, inline = arg.partition("=")
        if arg in names:
            if i + 1 >= len(argv):
                raise ValueError(f"{arg} needs a value")
            value, i = argv[i + 1], i + 2
        elif eq and flag.startswith("--") and flag in names:
            value, i = inline, i + 1
        else:
            rest.append(arg)
            i += 1
            continue
        if at is None:
            at = len(rest)
        values.append(value)
    return values, rest, at


def resolved_list(given: list):
    """The accessions of a discovery output, or None when `given` is one bare list the binary
    can read itself. An input that names none is an empty list, not an error. Prints what was
    recognised. Raises ValueError or OSError."""
    try:
        cohort = inputs.read(given)
    except inputs.Empty:
        # What `stratify --allow-empty` writes for a cohort that came to nothing. The walker
        # decides what an empty cohort is worth, by its own --allow-empty.
        print(f"[walk] input: {given[0]} is empty: 0 accessions", file=sys.stderr, flush=True)
        return []
    print(f"[walk] {inputs.describe(cohort)}", file=sys.stderr, flush=True)
    for note in cohort.notes:
        print(f"[warn] {note}.", file=sys.stderr)
    if len(cohort.targets) > 1:
        print("[warn] every one of them is walked; `disassembler stratify --target <NAME>` "
              "writes the list for one.", file=sys.stderr)
    if cohort.kind == inputs.ACCESSION_LIST and given != ["-"]:
        return None
    if not cohort.accessions:
        return []
    bad = [a for a in cohort.accessions if not inputs.ACCESSION.match(a)]
    if bad:
        shown = ", ".join(repr(a[:60]) for a in bad[:3]) + (", ..." if len(bad) > 3 else "")
        raise ValueError(
            f"{', '.join(given)}: {len(bad):,} of {len(cohort.accessions):,} values in the "
            f"accession column are not usable accessions ({shown}); an accession is up to 64 "
            f"letters, digits, '_' or '-'")
    # The order `stratify` writes with no bins, so both routes walk the same list.
    return cohort.accessions if cohort.scores is None else inputs.by_score(cohort.scores)


def run(args) -> int:
    argv = list(args.passthrough)
    try:
        bins, argv, _ = take_flag(argv, ("--walker-bin",))
    except ValueError as e:
        return helptext.fail("walk", e, EX_USAGE)
    resolved = _resolved_or_report(bins[-1] if bins else None)
    if not resolved:
        return EX_TOOL_NOT_FOUND
    if any(a in ("-h", "--help") for a in argv):
        return _help(resolved)
    if any(a in ("-V", "--version") for a in argv):
        return _version(resolved)

    os.environ["DISASSEMBLER_VERSION"] = __version__
    os.environ[PROG_ENV] = PROG
    os.environ.pop(ORIGIN_ENV, None)
    try:
        given, rest, at = take_flag(argv, INPUT_FLAGS)
    except ValueError:
        given = []  # the walker says what is missing
    if not given:
        return _exec(resolved, argv)
    try:
        accessions = resolved_list(given)
    except (OSError, ValueError) as e:
        return helptext.fail("walk", e)
    if accessions is None:
        return _exec(resolved, argv)

    os.environ[ORIGIN_ENV] = "\n".join(given)
    text = "".join(f"{a}\n" for a in accessions).encode()
    if os.name == "posix" and os.path.isdir("/dev/fd"):
        # Unnamed, so it is gone when the walker exits, however it exits.
        handover = tempfile.TemporaryFile()
        handover.write(text)
        handover.flush()
        handover.seek(0)
        os.set_inheritable(handover.fileno(), True)
        return _exec(resolved, [*rest[:at], "--input", f"/dev/fd/{handover.fileno()}",
                                *rest[at:]])
    with tempfile.NamedTemporaryFile(prefix="disassembler-walk-", suffix=".txt") as named:
        named.write(text)
        named.flush()
        return subprocess.run([resolved, *rest[:at], "--input", named.name,
                               *rest[at:]]).returncode


def _exec(binary: str, argv: list) -> int:
    # exec where possible, so signals and the exit code reach the caller unchanged.
    if os.name == "posix":
        sys.stdout.flush()
        sys.stderr.flush()
        os.execv(binary, [binary, *argv])
    return subprocess.run([binary, *argv]).returncode
