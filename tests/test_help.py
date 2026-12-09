#!/usr/bin/env python3
"""The five tools print one help layout, one usage-error format and one exit-status wording.

`stratify`, `tile`, `merge` and `sieve` print theirs through `disassembler.helptext`; `walk`
prints the walker binary's, which is held to the same layout here when the binary is built.
"""
import contextlib
import io
import os
import re
import subprocess
import sys
import unittest
from pathlib import Path

from disassembler import __version__, cli, helptext
from disassembler.cmd import walker as walk

REPO_ROOT = Path(__file__).resolve().parents[1]
REAL_WALKER = REPO_ROOT / "walker" / "target" / "release" / "logan-walker"
PYTHON_TOOLS = ("stratify", "tile", "merge", "sieve")

ENTRY = re.compile(r"^ {4}(-\w, --| {4}--)")
PAD = " " * helptext.COLUMN


def main(argv):
    """`(exit code, stdout, stderr)` of the command line, run in this process."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = cli.main(argv)
        except SystemExit as e:
            rc = e.code
    return rc, out.getvalue(), err.getvalue()


def entries(text):
    """`[(flag line, description, the lines as printed)]` for every option in a help text."""
    lines, found, i = text.splitlines(), [], 0
    while i < len(lines):
        if not ENTRY.match(lines[i]):
            i += 1
            continue
        block = [lines[i]]
        i += 1
        while i < len(lines) and lines[i].startswith(PAD):
            block.append(lines[i])
            i += 1
        first = block[0]
        if len(first) > helptext.COLUMN and first[helptext.COLUMN - 2:helptext.COLUMN] == "  ":
            head, text_lines = first[:helptext.COLUMN].rstrip(), [first[helptext.COLUMN:], *block[1:]]
        else:
            head, text_lines = first, block[1:]
        found.append((head, " ".join(ln.strip() for ln in text_lines), block))
    return found


def by_flag(text):
    """The description of each long flag."""
    return {re.search(r"--[\w-]+", head).group(): desc for head, desc, _ in entries(text)}


def sections(text):
    return [ln[:-1] for ln in text.splitlines() if re.fullmatch(r"[A-Z][A-Z /-]+:", ln)]


def walker_help():
    """`disassembler walk --help` as the built walker prints it, or None when it cannot."""
    if not REAL_WALKER.is_file():
        return None
    r = subprocess.run([str(REAL_WALKER), "--help"], capture_output=True, text=True,
                       env=dict(os.environ, DISASSEMBLER_PROG="disassembler walk"))
    return r.stdout if r.stdout.startswith("disassembler walk\n") else None


class Layout:
    """What every tool's help has to look like; `self.text` and `self.tool` are the subject."""

    def test_it_opens_with_the_command_and_its_usage_line(self):
        self.assertTrue(self.text.startswith(f"disassembler {self.tool}\n\n"), self.text[:80])
        self.assertIn(f"\n{helptext.usage(self.tool)}\n", self.text)

    def test_no_line_is_wider_than_the_layout(self):
        for line in self.text.splitlines():
            self.assertLessEqual(len(line), helptext.WIDTH, line)
            self.assertEqual(line, line.rstrip(), "trailing space")

    def test_it_is_divided_into_named_sections(self):
        names = sections(self.text)
        self.assertEqual(names[0], "USAGE")
        self.assertEqual(names[1:3], ["INPUT", "OUTPUT"])
        self.assertEqual(names[-1], "EXIT STATUS")

    def test_every_option_is_laid_out_the_same_way(self):
        found = entries(self.text)
        self.assertGreater(len(found), 5)
        for head, desc, block in found:
            with self.subTest(option=head.strip()):
                self.assertEqual(block, helptext.entry(head, desc),
                                 "expected:\n" + "\n".join(helptext.entry(head, desc)))
                self.assertTrue(desc, "no description")
                self.assertFalse(desc.endswith("."), "a description ends without a full stop")
                self.assertTrue(desc[0].isupper() or not desc[0].isalpha(), desc)

    def test_every_value_names_a_placeholder(self):
        for head, _, _ in entries(self.text):
            words = head.split()
            value = words[-1] if not words[-1].startswith("-") else None
            if value is not None:
                self.assertRegex(value, r"^(<[A-Z:]+>|\[<[A-Z:]+>\])$", head)

    def test_it_ends_with_help_version_and_the_shared_exit_wording(self):
        flags = [head.strip() for head, _, _ in entries(self.text)]
        self.assertEqual(flags[-2:], ["-h, --help", "-V, --version"])
        tail = self.text.rstrip("\n").split("\n")
        table = helptext.exit_status(self.tool)
        self.assertEqual(tail[-len(table):], table)

    def test_the_spellings_from_0_1_x_are_not_advertised(self):
        for old in ("--query", "--file", "--score-bin", "--accession-list", "-q,", "-f,", "-l,"):
            self.assertNotIn(old, self.text)

    def test_it_does_not_cite_the_code_or_an_earlier_release(self):
        for inside in ("see Config", "walker20k", "pre-0.2.0", "/tmp/"):
            self.assertNotIn(inside, self.text)


class TestStratifyHelp(Layout, unittest.TestCase):
    tool = "stratify"

    def setUp(self):
        rc, self.text, _ = main([self.tool, "--help"])
        self.assertEqual(rc, 0)


class TestTileHelp(TestStratifyHelp):
    tool = "tile"


class TestSieveHelp(TestStratifyHelp):
    tool = "sieve"


class TestMergeHelp(TestStratifyHelp):
    tool = "merge"

    def test_its_alignment_is_described_as_the_engines_describe_theirs(self):
        ours = by_flag(self.text)
        theirs = by_flag(main(["tile", "--help"])[1])
        for flag in ("--output", "--no-summary", "--allow-empty"):
            with self.subTest(flag=flag):
                self.assertEqual(ours[flag], theirs[flag])
        # And the flag that leaves a run for it names it.
        self.assertTrue(theirs["--no-merge"].endswith("for disassembler merge"))


class TestWalkHelp(Layout, unittest.TestCase):
    tool = "walk"

    def setUp(self):
        self.text = walker_help()
        if self.text is None:
            self.skipTest("walker/target/release/logan-walker is not built from this tree")

    def test_flags_shared_with_tile_read_the_same(self):
        ours, theirs = by_flag(self.text), by_flag(main(["tile", "--help"])[1])
        for flag, lead in helptext.SHARED.items():
            with self.subTest(flag=flag):
                self.assertTrue(ours[flag].startswith(lead), ours[flag])
                self.assertTrue(theirs[flag].startswith(lead), theirs[flag])
        for flag in ("--output", "--no-summary", "--allow-empty", "--no-merge",
                     "--per-accession", "--flagged", "--genetic-code", "--non-coding",
                     "--max-internal-stops", "--allow-frameshifts"):
            with self.subTest(flag=flag):
                self.assertEqual(ours[flag], theirs[flag])

    def test_the_on_request_note_is_the_shared_one(self):
        note = "\n".join("  " + ln for ln in helptext._wrap(helptext.ON_REQUEST,
                                                           helptext.WIDTH - 2))
        self.assertIn(f"\n\n{note}\n\n", self.text)
        self.assertIn(f"\n\n{note}\n\n", main(["tile", "--help"])[1])

    def test_disassembler_adds_its_own_options_to_the_input_section(self):
        r = subprocess.run([sys.executable, "-m", "disassembler", "walk", "--walker-bin",
                            str(REAL_WALKER), "--help"], capture_output=True, text=True,
                           env=dict(os.environ, PYTHONPATH=str(REPO_ROOT / "src")))
        self.assertEqual(r.returncode, 0, r.stderr)
        block = "\n".join(helptext.walk_block())
        self.assertEqual(r.stdout, self.text.replace("\nOUTPUT:\n", f"\n{block}\n\nOUTPUT:\n"))
        self.assertIn("--walker-bin <PATH>", r.stdout)
        self.assertLess(r.stdout.index("--walker-bin"), r.stdout.index("\nOUTPUT:\n"))
        for line in r.stdout.splitlines():
            self.assertLessEqual(len(line), helptext.WIDTH, line)

    def test_version_names_both(self):
        r = subprocess.run([sys.executable, "-m", "disassembler", "walk", "--walker-bin",
                            str(REAL_WALKER), "--version"], capture_output=True, text=True,
                           env=dict(os.environ, PYTHONPATH=str(REPO_ROOT / "src")))
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertRegex(r.stdout, rf"^disassembler walk {re.escape(__version__)} "
                                   r"\(logan-walker \d+\.\d+\.\d+\)\n$")

    def test_a_usage_error_reads_like_the_other_tools(self):
        r = subprocess.run([sys.executable, "-m", "disassembler", "walk", "--walker-bin",
                            str(REAL_WALKER)], capture_output=True, text=True,
                           env=dict(os.environ, PYTHONPATH=str(REPO_ROOT / "src")))
        self.assertEqual(r.returncode, 2)
        self.assertEqual(r.stdout, "")
        lines = r.stderr.splitlines()
        self.assertEqual(lines[:3], [*helptext.usage("walk").splitlines(), ""])
        self.assertTrue(lines[3].startswith("disassembler walk: error: the following arguments "
                                            "are required: "), lines[3])
        self.assertEqual(lines[4], "Run 'disassembler walk --help' for the options.")


class TestTopLevel(unittest.TestCase):
    def test_help_lists_the_five_commands(self):
        rc, out, _ = main(["--help"])
        self.assertEqual(rc, 0)
        self.assertTrue(out.startswith("disassembler\n\n"))
        self.assertIn("\nUSAGE:\n    disassembler <COMMAND> [OPTIONS]\n", out)
        listed = [ln.split()[0] for ln in out.split("COMMANDS:\n")[1].split("\n\n")[0].splitlines()]
        self.assertEqual(listed, ["stratify", "walk", "tile", "merge", "sieve"])
        for line in out.splitlines():
            self.assertLessEqual(len(line), helptext.WIDTH)

    def test_no_command_is_a_usage_error(self):
        rc, out, err = main([])
        self.assertEqual((rc, out), (2, ""))
        self.assertTrue(err.startswith("USAGE:\n    disassembler <COMMAND> [OPTIONS]\n\n"
                                       "disassembler: error: "), err)

    def test_every_command_answers_version(self):
        for tool in PYTHON_TOOLS:
            for flag in ("-V", "--version"):
                with self.subTest(tool=tool, flag=flag):
                    self.assertEqual(main([tool, flag]),
                                     (0, f"disassembler {tool} {__version__}\n", ""))


class TestUsageErrors(unittest.TestCase):
    def test_a_bare_command_prints_usage_and_what_is_missing(self):
        want = {"stratify": "-i/--input, -o/--output", "tile": "-r/--ref, -o/--output",
                "merge": "-i/--input, -o/--output", "sieve": "-i/--input, -o/--output"}
        for tool in PYTHON_TOOLS:
            with self.subTest(tool=tool):
                rc, out, err = main([tool])
                self.assertEqual((rc, out), (2, ""))
                self.assertEqual(
                    err,
                    f"{helptext.usage(tool)}\n"
                    f"disassembler {tool}: error: the following arguments are required: "
                    f"{want[tool]}\n"
                    f"Run 'disassembler {tool} --help' for the options.\n")

    def test_a_check_made_after_parsing_reads_the_same(self):
        rc, _, err = main(["tile", "--ref", "r.fa", "-o", "x.fasta"])
        self.assertEqual(rc, 2)
        self.assertEqual(
            err,
            f"{helptext.usage('tile')}\n"
            "disassembler tile: error: give exactly one of -i/--input and -d/--dataset\n"
            "Run 'disassembler tile --help' for the options.\n")

    def test_an_alias_from_0_1_x_still_parses(self):
        # Hidden from the help, not removed: each reaches the check after parsing.
        for argv in (["tile", "-q", "r.fa", "-f", "t.tsv", "-d", "x", "-o", "x.fasta"],
                     ["tile", "--query", "r.fa", "--file", "t.tsv", "-d", "x", "-o", "x.fasta"]):
            rc, _, err = main(argv)
            self.assertEqual(rc, 2)
            self.assertIn("give exactly one of", err)
        rc, _, err = main(["stratify", "-i", "/nonexistent/x", "-o", "/nonexistent/o.txt",
                           "--score-bin", "bad"])
        self.assertEqual(rc, 2)
        self.assertIn("must be LO:HI:N", err)

    def test_a_failed_run_is_one_line_with_no_usage(self):
        with contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(helptext.fail("sieve", "the input holds no records"), 1)
        self.assertEqual(err.getvalue(),
                         "disassembler sieve: error: the input holds no records\n")
        with contextlib.redirect_stderr(io.StringIO()) as err:
            helptext.fail("walk", FileNotFoundError(2, "No such file or directory", "x.tsv"))
        self.assertEqual(err.getvalue(),
                         "disassembler walk: error: x.tsv: No such file or directory\n")


class TestWalkBlock(unittest.TestCase):
    def test_it_goes_before_the_output_section(self):
        got = walk.with_walk_block("t\n\nINPUT:\n    -i, --input <FILE>\n\nOUTPUT:\n    -o\n")
        block = "\n".join(helptext.walk_block())
        self.assertEqual(got, f"t\n\nINPUT:\n    -i, --input <FILE>\n\n{block}\n\nOUTPUT:\n    -o\n")

    def test_a_help_with_no_output_section_gets_it_at_the_end(self):
        got = walk.with_walk_block("some other help\n")
        self.assertTrue(got.startswith("some other help\n\n"))
        self.assertIn("--walker-bin <PATH>", got)

    def test_the_exit_codes_each_tool_lists_are_known(self):
        for tool, codes in helptext.TOOL_EXITS.items():
            self.assertIn(tool, helptext.SYNOPSIS)
            for code in codes:
                self.assertIn(code, helptext.EXITS)


if __name__ == "__main__":
    unittest.main()
