"""Output naming: `-o FILE`, derived paths, staged writes, and the schema 3 summary."""

import argparse
import json
import tempfile
import unittest
from pathlib import Path

from disassembler import outputs
from disassembler import summary as summary_io

SPECS = {"table": ("accessions", "tsv"), "a2m": ("", "a2m")}


def parser():
    p = argparse.ArgumentParser()
    outputs.add_output_flag(p, help="primary")
    outputs.add_optional_output(p, "--table", SPECS["table"], help="t.")
    outputs.add_optional_output(p, "--a2m", SPECS["a2m"], help="a.")
    p.add_argument("--flag", action="store_true")
    return p


def resolved(argv):
    a = parser().parse_args(argv)
    return outputs.resolve(a.output, {"table": a.table, "a2m": a.a2m}, SPECS)


class TestDerive(unittest.TestCase):
    def test_the_final_extension_is_replaced(self):
        self.assertEqual(outputs.derive("out/erg11.fasta", "summary", "json"),
                         Path("out/erg11.summary.json"))
        self.assertEqual(outputs.derive("erg11.msa.fasta", "accessions", "tsv"),
                         Path("erg11.msa.accessions.tsv"))
        self.assertEqual(outputs.derive("noext", "summary", "json"), Path("noext.summary.json"))
        self.assertEqual(outputs.derive("x.fasta", "", "a2m"), Path("x.a2m"))


class TestResolve(unittest.TestCase):
    def test_nothing_optional_is_written_unless_asked(self):
        r = resolved(["-o", "x.fasta"])
        self.assertEqual(r, {"primary": Path("x.fasta"), "summary": Path("x.summary.json"),
                             "table": None, "a2m": None})

    def test_a_bare_flag_derives_and_a_value_names(self):
        r = resolved(["-o", "d/x.fasta", "--table", "--a2m", "elsewhere/y.a2m"])
        self.assertEqual(r["table"], Path("d/x.accessions.tsv"))
        self.assertEqual(r["a2m"], Path("elsewhere/y.a2m"))

    def test_a_bare_flag_does_not_swallow_the_next_flag(self):
        a = parser().parse_args(["-o", "x.fasta", "--table", "--flag"])
        self.assertIs(a.table, outputs.DERIVE)
        self.assertTrue(a.flag)

    def test_two_outputs_on_one_path_is_a_usage_error(self):
        for argv in (["-o", "x.fasta", "--table", "x.fasta"],
                     ["-o", "x.fasta", "--table", "x.summary.json"],
                     ["-o", "x.fasta", "--table", "y", "--a2m", "y"]):
            with self.assertRaises(outputs.UsageError):
                resolved(argv)

    def test_a_directory_is_not_a_primary_output(self):
        d = tempfile.mkdtemp()
        for bad in (d, "-", "out/"):
            with self.assertRaises(outputs.UsageError):
                outputs.resolve(bad, {}, SPECS)

    def test_an_output_may_not_overwrite_an_input(self):
        with self.assertRaises(outputs.UsageError):
            outputs.resolve("in.tsv", {}, SPECS, inputs=["in.tsv"])

    def test_stale_lists_only_unrequested_derived_names(self):
        self.assertEqual(outputs.stale("x.fasta", {"table": outputs.DERIVE, "a2m": None}, SPECS),
                         [Path("x.a2m")])


class TestStaged(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_nothing_appears_under_its_final_name_before_commit(self):
        st, final = outputs.Staged(), self.tmp / "sub" / "a.txt"
        with st.open(final) as f:
            f.write("new")
        self.assertFalse(final.exists())
        st.commit()
        self.assertEqual(final.read_text(), "new")
        self.assertEqual([p.name for p in final.parent.iterdir()], ["a.txt"])

    def test_abort_leaves_the_previous_file_and_no_part(self):
        final = self.tmp / "a.txt"
        final.write_text("old")
        st = outputs.Staged()
        with st.open(final) as f:
            f.write("new")
        st.abort()
        self.assertEqual(final.read_text(), "old")
        self.assertEqual([p.name for p in self.tmp.iterdir()], ["a.txt"])

    def test_commit_removes_stale_files_but_never_one_it_wrote(self):
        kept, stale = self.tmp / "a.txt", self.tmp / "old.tsv"
        stale.write_text("earlier run")
        st = outputs.Staged()
        with st.open(kept) as f:
            f.write("x")
        st.commit(remove=[stale, kept, self.tmp / "absent"])
        self.assertTrue(kept.exists())
        self.assertFalse(stale.exists())


class TestEmptyVerdict(unittest.TestCase):
    def test_empty_is_1_unless_allowed(self):
        self.assertEqual(outputs.empty_verdict("t", 3, False, "x"), 0)
        self.assertEqual(outputs.empty_verdict("t", 0, True, "x"), 0)
        self.assertEqual(outputs.empty_verdict("t", 0, False, "x"), 1)


class TestSummarySchema3(unittest.TestCase):
    def test_blocks_in_order_and_no_records(self):
        path = Path(tempfile.mkdtemp()) / "x.summary.json"
        summary_io.write(
            path,
            tool=summary_io.tool("t", "0"),
            inputs={"references": None, "source": summary_io.source("file", "in", 2)},
            settings={"k": 1},
            run=summary_io.run_block("ok", 0.0, 1.0, 2, 2),
            discards={},
            cohort={"n": 2},
        )
        data = json.loads(path.read_text())
        self.assertEqual(list(data), ["schema", "tool", "inputs", "settings", "run",
                                      "discards", "cohort"])
        self.assertEqual(data["schema"], 3)
        self.assertEqual([p.name for p in path.parent.iterdir()], ["x.summary.json"])


if __name__ == "__main__":
    unittest.main()
