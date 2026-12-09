#!/usr/bin/env python3
"""`--no-summary`: every tool takes it, writes everything else as before, and removes the
summary an earlier run left at the same name. The walker's side is in walker/tests/cli.rs."""
import contextlib
import io
import shutil
import tempfile
import unittest
from pathlib import Path

from disassembler import cli, helptext, outputs
from disassembler import summary as summary_io
from disassembler.cmd import sieve as sieve_cmd
from sievebin import sieve_or_skip

REF = ">gene\nATGGCTGAATAA\n"
TABLE = ("sgenome\tpident\tqcovHSP\tqstart\tqend\tqseq\tsseq\n"
         "SRR001\t100.0\t100.0\t1\t12\tATGGCTGAATAA\tATGGCTGAATAA\n")


def main(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = cli.main(argv)
        except SystemExit as e:
            rc = e.code
    return rc, out.getvalue(), err.getvalue()


class Work(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def write(self, name, text):
        p = self.dir / name
        p.write_text(text)
        return str(p)

    def check(self, argv, out_name):
        """Run `argv` with and without the flag: the same primary output, and the summary
        written, then gone."""
        out = self.dir / out_name
        summary = outputs.summary_path(out)
        rc, log, err = main([*argv, "-o", str(out)])
        self.assertEqual(rc, 0, err)
        self.assertTrue(summary.is_file())
        first = out.read_text()

        rc, log, err = main([*argv, "-o", str(out), "--no-summary"])
        self.assertEqual(rc, 0, err)
        self.assertEqual(out.read_text(), first)
        self.assertFalse(summary.exists(), "the earlier run's summary is removed")
        self.assertNotIn(summary.name, log)
        self.assertEqual(list(self.dir.glob("*.part")), [])
        return out, summary


class TestPaths(unittest.TestCase):
    def test_no_summary_path_is_resolved_and_its_name_is_free(self):
        paths = outputs.resolve("x.fasta", {"table": "x.summary.json"},
                                {"table": ("accessions", "tsv")}, summary=False)
        self.assertIsNone(paths["summary"])
        self.assertEqual(paths["table"], Path("x.summary.json"))
        with self.assertRaises(outputs.UsageError):
            outputs.resolve("x.fasta", {"table": "x.summary.json"},
                            {"table": ("accessions", "tsv")})

    def test_an_unwritten_summary_is_stale_and_a_written_one_is_not(self):
        off = outputs.resolve("x.fasta", {}, {}, summary=False)
        self.assertEqual(outputs.stale("x.fasta", off, {}), [Path("x.summary.json")])
        self.assertEqual(outputs.stale("x.fasta", outputs.resolve("x.fasta", {}, {}), {}), [])

    def test_writing_to_no_path_writes_nothing(self):
        self.assertIsNone(summary_io.write(
            None, tool=summary_io.tool("t", "0"), inputs={}, settings={},
            run=summary_io.run_block("ok", 0.0, 1.0, 1, 1), discards={}))


class TestStratify(Work):
    def test_the_list_is_written_without_a_summary(self):
        src = self.write("hits.txt", "SRR2\nSRR1\n")
        out, _ = self.check(["stratify", "-i", src], "cohort.txt")
        self.assertEqual(out.read_text(), "SRR2\nSRR1\n")

    def test_a_failed_run_writes_none_either(self):
        out = self.dir / "cohort.txt"
        rc, _, err = main(["stratify", "-i", str(self.dir / "absent.txt"), "-o", str(out),
                           "--no-summary"])
        self.assertEqual(rc, 1)
        self.assertIn("disassembler stratify: error: ", err)
        self.assertEqual(list(self.dir.iterdir()), [])


class TestTile(Work):
    def test_the_alignment_is_written_without_a_summary(self):
        argv = ["tile", "--ref", self.write("ref.fasta", REF), "-i",
                self.write("hits.tsv", TABLE)]
        out, _ = self.check(argv, "gene.fasta")
        self.assertIn(">REFERENCE_gene", out.read_text())

    def test_a_failed_run_writes_none_either(self):
        out = self.dir / "gene.fasta"
        rc, _, err = main(["tile", "--ref", self.write("ref.fasta", REF), "-i",
                           self.write("hits.tsv", "not a table\n"), "-o", str(out),
                           "--no-summary"])
        self.assertEqual(rc, 1, err)
        self.assertFalse(outputs.summary_path(out).exists())


class TestSieve(Work):
    @classmethod
    def setUpClass(cls):
        cls.bin = sieve_or_skip()

    def test_the_thinned_set_is_written_without_a_summary(self):
        src = self.write("in.fasta", ">a\n" + "ACGT" * 400 + "\n>b\n" + "ACGT" * 400 + "\n")
        out, summary = self.dir / "out.fasta", self.dir / "out.summary.json"
        for want_summary in (True, False):
            with contextlib.redirect_stdout(io.StringIO()):
                rc = sieve_cmd.sieve_run(src, out, summary=want_summary, sieve_bin=self.bin)
            self.assertEqual(rc, 0)
            self.assertEqual(out.read_text().splitlines()[0], ">a")
            self.assertEqual(summary.exists(), want_summary)

    def test_a_failed_run_writes_none_either(self):
        src = self.write("in.fasta", "")
        out = self.dir / "out.fasta"
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            rc = sieve_cmd.sieve_run(src, out, summary=False, sieve_bin=self.bin)
        self.assertEqual(rc, 1)
        self.assertEqual([p.name for p in self.dir.iterdir()], ["in.fasta"])


class TestMerge(Work):
    ROWS = (">REFERENCE_gene len=12 type=reference\nATGGCTGAATAA\n"
            ">SRR001 cov=1.0000 pid=100.00 status=CLEAN_FULL_LENGTH\nATGGCTGAATAA\n")

    def test_the_alignment_is_written_without_a_summary(self):
        out, _ = self.check(["merge", "-i", self.write("rows.fasta", self.ROWS)], "all.fasta")
        self.assertEqual(out.read_text().splitlines()[0],
                         ">REFERENCE_gene len=12 count=1 type=reference")
        self.assertEqual(sorted(p.name for p in self.dir.iterdir()),
                         ["all.fasta", "rows.fasta"])

    def test_a_failed_run_writes_none_either(self):
        src = self.write("rows.fasta", self.ROWS.replace("len=12", "len=13"))
        rc, _, err = main(["merge", "-i", src, "-o", str(self.dir / "all.fasta"),
                           "--no-summary"])
        self.assertEqual(rc, 1)
        self.assertIn("disassembler merge: error: ", err)
        self.assertEqual([p.name for p in self.dir.iterdir()], ["rows.fasta"])


class TestHelp(unittest.TestCase):
    def test_every_python_tool_offers_it_in_the_same_words(self):
        for tool in ("stratify", "tile", "merge", "sieve"):
            with self.subTest(tool=tool):
                _, text, _ = main([tool, "--help"])
                want = "\n".join(helptext.entry(helptext.flag_head(None, "--no-summary"),
                                                helptext.SHARED["--no-summary"]))
                self.assertIn(f"\n{want}\n", text)
                self.assertLess(text.index("-o, --output"), text.index("--no-summary"))
                self.assertLess(text.index("--no-summary"), text.index("--allow-empty"))


if __name__ == "__main__":
    unittest.main()
