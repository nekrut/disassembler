"""Find a sieve binary new enough for the wrapper, or skip the test class."""

import subprocess
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SUBMODULE = REPO / "extern" / "kmer-diversity-sieve"


def sieve_or_skip() -> str:
    """Path of a usable `l1_pipeline_serial`. Raises `SkipTest` with the reason otherwise.

    Looked for as the wrapper does ($DISASSEMBLER_SIEVE_BIN, PATH, the submodule), building
    the submodule first if it has never been built.
    """
    from disassembler import resolve

    built = SUBMODULE / "l1_pipeline_serial"
    if not built.exists() and (SUBMODULE / "Makefile").is_file():
        subprocess.run(["make", "serial"], cwd=SUBMODULE, capture_output=True, text=True)
    path = resolve.resolve_sieve()
    if not path:
        raise unittest.SkipTest("no sieve binary: set DISASSEMBLER_SIEVE_BIN, or run "
                                "`git submodule update --init` and `make serial`")
    err = resolve.sieve_version_error(path)
    if err:
        raise unittest.SkipTest(f"sieve binary too old for the wrapper: {err}")
    return path
