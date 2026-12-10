"""Output paths, flag names and exit codes shared by every tool.

`-o FILE` names a tool's one default output. Every other output has its own flag whose path
may be omitted, in which case it is derived from `-o`. Nothing is written anywhere unnamed.
"""

from __future__ import annotations

import os
from pathlib import Path

from disassembler import helptext

# The suite's exit codes (the table under `run` in docs/summaries.md).
EX_OK = 0
EX_FAIL = 1            # bad input, I/O error, or an empty primary output without --allow-empty
EX_USAGE = 2
EX_ALL_ERRORED = 3     # walker: every accession errored
EX_SOME_ERRORED = 4    # walker: output written, some accessions errored
EX_TEMPFAIL = 75       # input not ready, retry
EX_TOOL_NOT_FOUND = 127  # a required program is missing or too old


class _Derive:
    def __repr__(self):
        return "<derived from -o>"


DERIVE = _Derive()   # an optional-output flag given without a path


class UsageError(ValueError):
    """A problem with how outputs were named. Exit 2."""


def derive(primary, word: str, ext: str) -> Path:
    """The path of a sibling output: `primary` with its final extension replaced.

    `derive("out/erg11.fasta", "summary", "json")` is `out/erg11.summary.json`.
    """
    p = Path(primary)
    return p.with_name(f"{p.stem}.{word}.{ext}" if word else f"{p.stem}.{ext}")


def summary_path(primary) -> Path:
    return derive(primary, "summary", "json")


def add_output_flag(parser, help: str) -> None:
    parser.add_argument("-o", "--output", required=True, metavar="<FILE>",
                        help=f"{help}. A summary is written beside it as "
                             f"<-o stem>.summary.json")


def add_ref_flag(parser, *aliases, help: str, required: bool = True) -> None:
    parser.add_argument("--ref", "-r", *aliases, dest="ref", required=required,
                        metavar="<FASTA>", help=help)


def add_input_flag(parser, *aliases, help: str, required: bool = True, **kw) -> None:
    parser.add_argument("--input", "-i", *aliases, dest="input", required=required,
                        metavar="<FILE>", help=help, **kw)


def add_no_summary(parser) -> None:
    parser.add_argument("--no-summary", action="store_true",
                        help=helptext.SHARED["--no-summary"])


def add_allow_empty(parser, what: str) -> None:
    parser.add_argument("--allow-empty", action="store_true",
                        help=f"Exit 0 when {what} is empty. Errors are never forgiven")


def add_optional_output(parser, flag: str, spec: tuple, help: str) -> None:
    """An on-request output. `flag` alone derives the path from `-o`; `flag FILE` names it."""
    word, ext = spec
    name = f"<-o stem>.{word}.{ext}" if word else f"<-o stem>.{ext}"
    parser.add_argument(flag, nargs="?", const=DERIVE, default=None, metavar="<FILE>",
                        help=f"{help} [{name}]")


def _shown(name: str) -> str:
    """An output as the command line names it."""
    return {"primary": "-o", "summary": "the summary"}.get(name, "--" + name.replace("_", "-"))


class Paths(dict):
    """What `resolve` returns: each output's path by name, and in `inputs` the files the run
    reads, symlinks followed, so nothing that tidies up afterwards can take one for its own."""

    inputs: frozenset = frozenset()


def resolve(primary, requested: dict, specs: dict, inputs=(), summary: bool = True) -> Paths:
    """Paths for a run: `{"primary", "summary", <each optional output or None>}`.

    `requested` maps an output's name to None (not asked for), `DERIVE`, or a path.
    `summary` is None under `--no-summary`.
    Raises `UsageError` when `-o` is unusable, two files would land on one path, or an output
    would replace an input. Paths are compared as the files they name: `-i link -o target`,
    with `link` pointing at `target`, read the alignment and then wrote over it.
    """
    raw = str(primary)
    primary = Path(primary)
    if raw in ("", "-") or raw.endswith(("/", os.sep)) or primary.is_dir():
        raise UsageError(f"-o {raw!r} must name a file: it is the primary output, and the "
                         f"other outputs are named after it")
    out = Paths({"primary": primary, "summary": summary_path(primary) if summary else None})
    for name, (word, ext) in specs.items():
        want = requested.get(name)
        out[name] = None if want is None else (
            derive(primary, word, ext) if want is DERIVE else Path(want))

    seen = {}
    for name, path in out.items():
        if path is None:
            continue
        key = os.path.realpath(path)
        if key in seen:
            raise UsageError(f"{_shown(seen[key])} and {_shown(name)} would both be written "
                             f"to {path}")
        seen[key] = name
    given = [str(src) for src in inputs if src and str(src) != "-"]
    for src in given:
        key = os.path.realpath(src)
        if key in seen:
            raise UsageError(f"{_shown(seen[key])} would overwrite the input {src}")
        for name, path in out.items():
            if path is None:
                continue
            # Each output is written beside itself as `<name>.part` and renamed into place.
            if os.path.realpath(f"{path}.part") == key:
                raise UsageError(f"{_shown(name)} is written through {path}.part, which is "
                                 f"the input {src}")
            if os.path.isdir(src) and os.path.realpath(path).startswith(key + os.sep):
                raise UsageError(f"{_shown(name)} would be written into {src}, which is read "
                                 f"as input")
    out.inputs = frozenset(os.path.realpath(src) for src in given)
    return out


def stale(primary, requested: dict, specs: dict) -> list:
    """Derived-name files of outputs this run was not asked for.

    A rerun with fewer outputs would otherwise leave an earlier run's files beside the new
    primary, looking like part of it. Explicitly named files are never candidates. The
    summary is one when `requested` (the result of `resolve`) holds it as None. A file this
    run read is never one, whatever it is called: `--input subset.filtered.tsv -o subset.txt`
    put the input at the name of an output that was not asked for.
    """
    gone = [derive(primary, word, ext) for name, (word, ext) in specs.items()
            if requested.get(name) is None]
    if requested.get("summary", True) is None:
        gone.append(summary_path(primary))
    return not_inputs(requested, gone)


def not_inputs(paths: dict, candidates) -> list:
    """`candidates` without the files `paths` (the result of `resolve`) records as inputs."""
    inputs = getattr(paths, "inputs", frozenset())
    return [p for p in candidates if os.path.realpath(p) not in inputs]


class Staged:
    """Write each output to `<path>.part` and rename them all in on `commit`."""

    def __init__(self):
        self._parts = {}   # final path -> part path

    def part(self, path) -> Path:
        path = Path(path)
        if path not in self._parts:
            path.parent.mkdir(parents=True, exist_ok=True)
            self._parts[path] = path.with_name(path.name + ".part")
        return self._parts[path]

    def open(self, path, mode: str = "w"):
        return open(self.part(path), mode, encoding="utf-8")

    def abort(self) -> None:
        for part in self._parts.values():
            part.unlink(missing_ok=True)

    def commit(self, remove=()) -> None:
        for final, part in self._parts.items():
            if part.exists():
                os.replace(part, final)
        for path in remove:
            if Path(path) not in self._parts:
                Path(path).unlink(missing_ok=True)


def empty_verdict(tool: str, n: int, allow_empty: bool, what: str) -> int:
    """The exit code for a run that otherwise worked: 1 if its primary output is empty."""
    if n > 0 or allow_empty:
        return EX_OK
    return helptext.fail(tool, f"{what} is empty; pass --allow-empty to accept that as a "
                               f"good run")


def usage_error(tool: str, e: Exception) -> int:
    return helptext.fail(tool, e, EX_USAGE)


__all__ = [
    "DERIVE", "Paths", "EX_ALL_ERRORED", "EX_FAIL", "EX_OK", "EX_SOME_ERRORED", "EX_TEMPFAIL",
    "EX_TOOL_NOT_FOUND", "EX_USAGE", "Staged", "UsageError", "add_allow_empty",
    "add_input_flag", "add_no_summary", "add_optional_output", "add_output_flag",
    "add_ref_flag", "derive",
    "empty_verdict", "not_inputs", "resolve", "stale", "summary_path", "usage_error",
]
