#!/usr/bin/env python3
"""This package refuses a logan-walker older than it needs.

From 0.2.0 that is a walker older than 0.2.0: `walk` speaks its command line, and 0.1.x has
another. The guard itself is older, and this is why it exists at run time.

The only published 0.1.1 biocontainer, `disassembler:0.1.1--pyhdfd78af_0`, carries
disassembler 0.1.1 beside **logan-walker 0.1.0**: the recipe floor was `>=0.1.0,<0.2` and the
image was built three days before walker 0.1.1 reached the channel. Everything run from that
image behaves like 0.1.0, which picks the multi-anchor primary by `cov` rather than `matched`
(62% of a 20,000-accession SARS-CoV-2 run tagged XBB.1.5, one of the shortest references,
against 43% Delta, the cohort's real mix) and has no prune-span guard. The 0.1.0 summary JSON
has no `settings` block, so nothing in a user's outputs says which walker produced them.

A recipe floor only constrains the build. This is the stronger guard: it also catches a stale
conda environment, a `--walker-bin` pointed at an old build, and a hand-built binary on PATH.
"""
import contextlib
import io
import os
import tempfile
import unittest
from pathlib import Path

from disassembler.resolve import MIN_WALKER_VERSION, walker_version_error

REPO_ROOT = Path(__file__).resolve().parents[1]


def stub(dir_path: Path, text: str) -> str:
    p = dir_path / "logan-walker"
    p.write_text(text)
    p.chmod(0o755)
    return str(p)


class TestWalkerVersionFloor(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def say(self, version: str) -> str | None:
        return walker_version_error(
            stub(self.dir, f'#!/bin/sh\necho "logan-walker {version}"\n'))

    def test_the_floor_is_the_release_whose_command_line_walk_speaks(self):
        self.assertEqual(MIN_WALKER_VERSION, (0, 2, 0))

    def test_an_old_walker_is_refused_with_both_versions_and_what_to_do(self):
        err = self.say("0.1.1")
        self.assertIsNotNone(err, "the last walker with the old command line must be refused")
        self.assertIn("is logan-walker 0.1.1", err)
        self.assertIn("needs logan-walker >= 0.2.0", err)
        self.assertIn("'logan-walker>=0.2.0'`", err, "quoted: a bare >= is a redirect")
        self.assertIn("cargo build --release", err)
        self.assertNotIn("biocontainer", err, "that advice was for 0.1.1 beside walker 0.1.0")

    def test_the_floor_itself_and_anything_newer_passes(self):
        for v in (".".join(map(str, MIN_WALKER_VERSION)), "0.2.1", "0.3.0", "1.0.0"):
            with self.subTest(version=v):
                self.assertIsNone(self.say(v))

    def test_an_older_patch_minor_and_major_are_refused(self):
        for v in ("0.0.9", "0.1.0", "0.1.1", "0.1.9"):
            with self.subTest(version=v):
                self.assertIsNotNone(self.say(v))

    def test_output_that_is_not_a_walker_is_refused_rather_than_guessed_at(self):
        err = walker_version_error(stub(self.dir, '#!/bin/sh\necho "GraphAligner 1.0.17b"\n'))
        self.assertIsNotNone(err)
        self.assertIn("unrecognised", err)

    def test_a_binary_that_cannot_run_is_refused(self):
        err = walker_version_error(str(self.dir / "does-not-exist"))
        self.assertIsNotNone(err)
        self.assertIn("cannot run --version", err)

    def test_the_walker_in_this_checkout_meets_the_floor(self):
        # The source of truth for what this package ships against.
        cargo = (REPO_ROOT / "walker" / "Cargo.toml").read_text()
        line = next(l for l in cargo.splitlines() if l.startswith("version"))
        ver = tuple(int(x) for x in line.split('"')[1].split("-")[0].split("."))
        self.assertGreaterEqual(ver, MIN_WALKER_VERSION,
                                f"walker/Cargo.toml is {ver}, below the floor this package "
                                f"enforces at run time")

    def test_walk_refuses_an_old_binary_before_running_it(self):
        import argparse
        from disassembler.cmd import walker as walker_cmd
        old = stub(self.dir, '#!/bin/sh\necho "logan-walker 0.1.0"\n')
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            rc = walker_cmd.run(argparse.Namespace(passthrough=["--walker-bin", old, "-a", "SRR1"]))
        self.assertEqual(rc, 127)
        self.assertIn("0.1.0", err.getvalue())


if __name__ == "__main__":
    unittest.main()
