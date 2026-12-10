"""Locate the external binaries this suite shells out to.

Two binaries live outside the Python package:

  * `logan-walker` (the Rust binary in `walker/target/release/`)
  * `l1_pipeline_serial` (the k-mer diversity sieve in `extern/kmer-diversity-sieve/`)

Resolution order, in both cases:

  1. An explicit path on the caller (e.g. `--walker-bin`).
  2. An environment override (`DISASSEMBLER_WALKER_BIN`, `DISASSEMBLER_SIEVE_BIN`).
  3. `PATH`.
  4. In-tree build under the repo root, discovered by walking up from this file.

A path that was named, by the flag or by the variable, is used or reported missing: it
never falls back to another binary, which would run a different build than the one asked for
and say nothing.

Returns a runnable path or None. `Path.is_file()` accepted files without the execute
bit and let the run die deep in subprocess with a bare PermissionError; `os.access(...,
X_OK)` is the same check `shutil.which` uses on PATH entries.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path


def _repo_root() -> Path:
    # src/disassembler/resolve.py -> repo root is three parents up.
    return Path(__file__).resolve().parents[2]


def _executable(p: str | os.PathLike | None) -> str | None:
    if not p:
        return None
    q = Path(p)
    if q.is_file() and os.access(q, os.X_OK):
        return str(q)
    return None


def _from_path(name: str) -> str | None:
    return shutil.which(name)


def _named(tool: str, explicit) -> tuple:
    """`(path, how it was named)` when the flag or the variable names a binary, else None."""
    t = TOOLS[tool]
    if explicit:
        return str(explicit), t["flag"]
    if os.environ.get(t["env"]):
        return os.environ[t["env"]], f"${t['env']}"
    return None


def _resolve(tool: str, explicit, in_tree: Path) -> str | None:
    named = _named(tool, explicit)
    if named:
        return _executable(named[0])
    return _from_path(TOOLS[tool]["file"]) or _executable(in_tree)


def resolve_walker(explicit: str | None = None) -> str | None:
    """Locate `logan-walker`. See module docstring for resolution order."""
    return _resolve("walker", explicit,
                    _repo_root() / "walker" / "target" / "release" / "logan-walker")


def resolve_sieve(explicit: str | None = None) -> str | None:
    """Locate `l1_pipeline_serial`. See module docstring for resolution order."""
    return _resolve("sieve", explicit,
                    _repo_root() / "extern" / "kmer-diversity-sieve" / "l1_pipeline_serial")


# What each tool is called, where it comes from, and how to build it. The four sites that
# report a missing binary used to write their own message: `sieve` said "put it on PATH"
# without naming the file it looks for (`l1_pipeline_serial`, not `kmer-diversity-sieve`,
# which is what a user would reasonably install) or the environment override, and the
# composites exited 1 where the stages exited 127.
TOOLS = {
    "walker": {
        "file": "logan-walker",
        "env": "DISASSEMBLER_WALKER_BIN",
        "flag": "--walker-bin",
        "build": "cd walker && cargo build --release",
        "conda": "conda install -c conda-forge -c bioconda logan-walker",
    },
    "sieve": {
        "file": "l1_pipeline_serial",
        "env": "DISASSEMBLER_SIEVE_BIN",
        "flag": "--sieve-bin",
        "build": "cd extern/kmer-diversity-sieve && make serial",
        "conda": "conda install -c conda-forge -c bioconda kmer-diversity-sieve",
    },
}

EX_TOOL_NOT_FOUND = 127


class ToolNotFound(RuntimeError):
    """A required external binary could not be resolved. Exit 127, as a shell would."""


def not_found_message(tool: str, explicit: str | None = None) -> str:
    """One message naming the file, the resolution order, and how to get it; or, when a
    path was named, that path and how it was named."""
    t = TOOLS[tool]
    named = _named(tool, explicit)
    if named and not _executable(named[0]):
        return (f"{named[0]} (given as {named[1]}) is not an executable file, so no "
                f"{t['file']} was run. Nothing else is tried when a path is named.")
    return (
        f"{t['file']} not found. It is looked for as {t['flag']}, then "
        f"${t['env']}, then on PATH, then in this checkout. Build it "
        f"(`{t['build']}`) or install it (`{t['conda']}`)."
    )


# The published biocontainer `disassembler:0.1.1--pyhdfd78af_0` carries disassembler
# 0.1.1 beside **logan-walker 0.1.0**: the recipe floor was `>=0.1.0,<0.2` and the image was
# built three days before walker 0.1.1 reached the channel. Everything run from that image
# behaves like 0.1.0, which picks the multi-anchor primary by `cov` rather than `matched` (62%
# of a 20,000-accession SARS-CoV-2 run tagged XBB.1.5, one of the shortest references, against
# 43% Delta, the cohort's real mix) and has no prune-span guard. The 0.1.0 summary JSON has no
# `settings` block, so nothing in a user's outputs reveals which walker produced them.
#
# A recipe floor only constrains the build. This is the stronger guard: it also catches a stale
# conda environment, an `--walker-bin` pointed at an old build, and a hand-built binary on PATH.
#
# 0.2.0 because `walk` speaks that walker's command line (`--input`, `-o FILE`, the optional
# outputs). An older walker would refuse it one unknown flag at a time.
MIN_WALKER_VERSION = (0, 2, 0)
_WALKER_VER = re.compile(r"^logan-walker (\d+)\.(\d+)\.(\d+)")


def walker_version_error(path: str) -> str | None:
    """None if `path` is a new enough `logan-walker`, else a message naming what is wrong."""
    try:
        out = subprocess.run([path, "--version"], capture_output=True, text=True,
                             stdin=subprocess.DEVNULL, timeout=30).stdout.strip()
    except (OSError, subprocess.SubprocessError) as e:
        return f"{path}: cannot run --version ({e})"
    m = _WALKER_VER.match(out)
    if not m:
        return f"{path}: unrecognised --version output {out!r}"
    if tuple(map(int, m.groups())) < MIN_WALKER_VERSION:
        need = ".".join(map(str, MIN_WALKER_VERSION))
        t = TOOLS["walker"]
        return (f"{path} is logan-walker {'.'.join(m.groups())}; this disassembler needs "
                f"logan-walker >= {need}. Install it "
                f"(`conda install -c conda-forge -c bioconda 'logan-walker>={need}'`) or "
                f"build the one in this checkout (`{t['build']}`).")
    return None


# The sieve wrapper relies on flags added in kmer-diversity-sieve 0.3.0 (--output, --dedup,
# --emit-by-record, --no-month-partition). An older binary ignores flags it does not know, so
# it would run with its month partition on and its headers cut at 255 characters, and say
# nothing. It also has no --version, which is how it is recognised.
MIN_SIEVE_VERSION = (0, 3, 0)
_SIEVE_VER = re.compile(r"^kmer-diversity-sieve (\d+)\.(\d+)\.(\d+)")


def sieve_version(path: str) -> tuple | None:
    """`(major, minor, patch)` of the sieve binary at `path`, or None if it does not say."""
    try:
        out = subprocess.run([path, "--version"], capture_output=True, text=True,
                             stdin=subprocess.DEVNULL, timeout=30).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None
    m = _SIEVE_VER.match(out)
    return tuple(map(int, m.groups())) if m else None


def sieve_version_error(path: str) -> str | None:
    """None if `path` is a new enough sieve binary, else a message naming what is wrong."""
    need = ".".join(map(str, MIN_SIEVE_VERSION))
    got = sieve_version(path)
    if got is None:
        return (f"{path} does not answer --version, so it is older than "
                f"kmer-diversity-sieve {need}, which this disassembler needs. Rebuild it "
                f"(`{TOOLS['sieve']['build']}`), install a newer one, or point "
                f"${TOOLS['sieve']['env']} at one.")
    if got < MIN_SIEVE_VERSION:
        return (f"{path} is kmer-diversity-sieve {'.'.join(map(str, got))}; this "
                f"disassembler needs >= {need}.")
    return None
