"""A binary that was named is the one that runs, or the run stops."""
import os
import unittest
from unittest import mock

from disassembler import resolve
from disassembler.cli import main


class TestNamedBinary(unittest.TestCase):
    MISSING = "/nonexistent/binary"

    def test_a_missing_flag_path_does_not_fall_back(self):
        self.assertIsNone(resolve.resolve_sieve(self.MISSING))
        self.assertIsNone(resolve.resolve_walker(self.MISSING))

    def test_a_missing_variable_path_does_not_fall_back(self):
        for tool, find in (("sieve", resolve.resolve_sieve), ("walker", resolve.resolve_walker)):
            with mock.patch.dict(os.environ, {resolve.TOOLS[tool]["env"]: self.MISSING}):
                self.assertIsNone(find())
                self.assertIn(f"${resolve.TOOLS[tool]['env']}", resolve.not_found_message(tool))

    def test_the_flag_wins_over_the_variable(self):
        with mock.patch.dict(os.environ, {"DISASSEMBLER_SIEVE_BIN": self.MISSING}):
            self.assertEqual(resolve.resolve_sieve("/bin/sh"), "/bin/sh")

    def test_the_message_names_the_path_and_the_flag(self):
        msg = resolve.not_found_message("sieve", self.MISSING)
        self.assertIn(self.MISSING, msg)
        self.assertIn("--sieve-bin", msg)

    def test_walk_and_sieve_exit_127(self):
        self.assertEqual(main(["walk", "--walker-bin", self.MISSING, "--version"]), 127)
        self.assertEqual(main(["sieve", "-i", "x.fasta", "-o", "y.fasta", "--sieve-bin",
                               self.MISSING]), 127)


if __name__ == "__main__":
    unittest.main()
