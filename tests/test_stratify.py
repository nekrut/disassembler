"""stratify: a cohort from any discovery output, by bins or passed through."""

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

from disassembler import cli
from disassembler.cmd import stratify
from disassembler.cmd import tiler

LEX_HEADER = "query\tqlen\thits\tsgenome\tsseqid\tqcovGnm\tpident\tqcovHSP\tqstart\tqend\tqseq\tsseq\n"
REF = "ATGGCTGAATAA"


def lex_row(genome, cov, query="gene"):
    return f"{query}\t12\t1\t{genome}\tc1\t{cov}\t100.0\t100.0\t1\t12\t{REF}\t{REF}\n"


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.out = self.tmp / "out" / "cohort.txt"

    def write(self, name, text):
        p = self.tmp / name
        p.write_text(text)
        return str(p)

    def kmindex(self, scores, record="gene", name="k.json"):
        return self.write(name, json.dumps({"idx": {record: scores}}))

    def run_cli(self, *argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                rc = cli.main(["stratify", "-o", str(self.out), *argv])
            except SystemExit as e:
                rc = e.code
        return rc, out.getvalue(), err.getvalue()

    def picked(self):
        return self.out.read_text().split()

    def summary(self):
        return json.loads(self.out.with_suffix(".summary.json").read_text())


class TestPrimitives(unittest.TestCase):
    def test_the_pick_is_evenly_spaced_and_repeatable(self):
        items = list(range(10))
        self.assertEqual(stratify.stratified_sample(items, 5), [0, 2, 4, 6, 8])
        self.assertEqual(stratify.stratified_sample(items, 3), [0, 3, 6])
        self.assertEqual(stratify.stratified_sample(items, 20), items)
        self.assertEqual(stratify.stratified_sample(items, 0), [])

    def test_bin_specs(self):
        self.assertEqual(stratify.parse_bin_spec("0.5:1.0:10"), (0.5, 1.0, 10))
        self.assertEqual(stratify.parse_bin_spec("80:100:0"), (80.0, 100.0, 0))
        for bad in ("0.5:1.0", "a:b:c", "1.0:0.5:3", "0.5:0.5:3", "0:1:-1"):
            with self.assertRaises(ValueError, msg=bad):
                stratify.parse_bin_spec(bad)

    def test_a_bin_is_half_open_except_at_the_highest_score_present(self):
        self.assertTrue(stratify.in_bin(0.5, 0.5, 0.8, 1.0))
        self.assertFalse(stratify.in_bin(0.8, 0.5, 0.8, 1.0))
        self.assertTrue(stratify.in_bin(1.0, 0.8, 1.0, 1.0))
        self.assertTrue(stratify.in_bin(100.0, 80, 100, 100.0))
        self.assertFalse(stratify.in_bin(100.0, 80, 100, 250.0))

    def test_overlap_is_refused_including_at_a_closed_top_edge(self):
        stratify.assert_bins_disjoint([(0, 0.5, 1), (0.5, 1.0, 1)])
        with self.assertRaises(ValueError):
            stratify.assert_bins_disjoint([(0, 0.6, 1), (0.5, 1.0, 1)])
        stratify.assert_bins_disjoint([(0.5, 1.0, 1), (1.0, 2.0, 1)], top=2.0)
        with self.assertRaises(ValueError):
            stratify.assert_bins_disjoint([(0.5, 1.0, 1), (1.0, 2.0, 1)], top=1.0)


class TestKmindex(Base):
    def test_a_json_object_that_is_not_a_result_is_refused_even_when_empty_is_allowed(self):
        # Both were exit 0: the scores file as a cohort of nothing, the summary as a cohort
        # of its own key names.
        flat = self.write("scores.json", json.dumps({"SRR1": 0.9, "SRR2": 0.8}))
        ours = self.write("x.summary.json", json.dumps(
            {"schema": 3, "tool": {"name": "tile"}, "cohort": {"tiers": {"clean_full": 10}}}))
        for path, needle in ((flat, "not a kmindex result"), (ours, "summary of a disassembler")):
            with self.subTest(path=path):
                rc, _o, err = self.run_cli("-i", path, "--allow-empty")
                self.assertEqual(rc, 1, err)
                self.assertIn(needle, err)
                self.assertFalse(self.out.exists())
                run = self.summary()["run"]
                self.assertEqual((run["status"], run["exit_code"]), ("failed", 1))
                self.assertIn(needle, run["error"])

    def test_no_bins_passes_everything_through_in_score_order(self):
        rc, out, err = self.run_cli("-i", self.kmindex({"SRR3": 0.2, "SRR1": 0.9, "SRR2": 0.9}))
        self.assertEqual(rc, 0, err)
        self.assertEqual(self.picked(), ["SRR1", "SRR2", "SRR3"])
        self.assertIn("kmindex JSON", out)
        self.assertIn("3 accessions", out)

    def test_bins_sample_per_bin_and_the_top_score_is_in_the_top_bin(self):
        scores = {f"SRR{i:02d}": i / 10 for i in range(1, 11)}      # 0.1 .. 1.0
        rc, _o, err = self.run_cli("-i", self.kmindex(scores),
                                   "--bin", "0.5:1.0:3", "--bin", "0.1:0.5:2")
        self.assertEqual(rc, 0, err)
        # [0.5, 1.0] holds 0.5..1.0 (six), evenly spaced three; [0.1, 0.5) holds four, two.
        self.assertEqual(self.picked(), ["SRR10", "SRR08", "SRR06", "SRR04", "SRR02"])

    def test_score_bin_is_still_accepted(self):
        rc, _o, err = self.run_cli("-i", self.kmindex({"SRR1": 0.9}), "--score-bin", "0:1:5")
        self.assertEqual((rc, self.picked()), (0, ["SRR1"]), err)

    def test_shard_files_and_a_directory_merge_to_the_best_score(self):
        d = self.tmp / "shards"
        d.mkdir()
        (d / "a").write_text(json.dumps({"i1": {"gene": {"SRR1": 0.2, "SRR2": 0.7}}}))
        (d / "b").write_text(json.dumps({"i2": {"gene": {"SRR1": 0.9}}}))
        rc, _o, err = self.run_cli("-i", str(d))
        self.assertEqual((rc, self.picked()), (0, ["SRR1", "SRR2"]), err)
        rc, _o, err = self.run_cli("-i", str(d / "a"), "-i", str(d / "b"))
        self.assertEqual((rc, self.picked()), (0, ["SRR1", "SRR2"]), err)

    def test_several_records_are_pooled_with_a_warning_and_target_keeps_one(self):
        path = self.write("k.json", json.dumps(
            {"i": {"alpha": {"SRR1": 0.3, "SRR2": 0.8}, "beta": {"SRR1": 0.9}}}))
        rc, _o, err = self.run_cli("-i", path)
        self.assertEqual((rc, self.picked()), (0, ["SRR1", "SRR2"]))
        self.assertIn("2 records (alpha, beta)", err)
        self.assertEqual(self.summary()["inputs"]["records"], ["alpha", "beta"])
        rc, _o, err = self.run_cli("-i", path, "--target", "alpha")
        self.assertEqual((rc, self.picked()), (0, ["SRR2", "SRR1"]))
        self.assertNotIn("records (", err)
        rc, _o, err = self.run_cli("-i", path, "--target", "gamma")
        self.assertEqual(rc, 1)
        self.assertIn("alpha, beta", err)


class TestLexicmap(Base):
    def table(self):
        return self.write("hits.tsv", LEX_HEADER + lex_row("SRR1", 100.0) + lex_row("SRR2", 55.5)
                          + lex_row("SRR2", 55.5) + lex_row("SRR3", 91.0))

    def test_the_default_score_is_qcovgnm_on_its_own_scale(self):
        rc, out, err = self.run_cli("-i", self.table(), "--bin", "90:100:5")
        self.assertEqual(rc, 0, err)
        self.assertEqual(self.picked(), ["SRR1", "SRR3"])
        self.assertIn("qcovGnm: 55.5 to 100", out)

    def test_bins_on_the_wrong_scale_say_so(self):
        rc, _o, err = self.run_cli("-i", self.table(), "--bin", "0.9:1.0:5")
        self.assertEqual(rc, 1)
        self.assertIn("no bin overlaps the scores present (qcovGnm: 55.5 to 100)", err)
        self.assertEqual(self.picked(), [])

    def test_the_filtered_table_holds_the_chosen_rows_and_tiles_unchanged(self):
        table = self.table()
        rc, _o, err = self.run_cli("-i", table, "--bin", "50:60:5", "--filtered-table")
        self.assertEqual(rc, 0, err)
        filtered = self.out.with_name("cohort.filtered.tsv")
        self.assertEqual(filtered.read_text(), LEX_HEADER + lex_row("SRR2", 55.5) * 2)

        ref = self.write("ref.fasta", f">gene\n{REF}\n")
        aln = self.tmp / "aln.fasta"
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            rc = cli.main(["tile", "--ref", ref, "--input", str(filtered), "-o", str(aln),
                           "--accession-table"])
        self.assertEqual(rc, 0)
        rows = aln.with_name("aln.accessions.tsv").read_text().splitlines()[1:]
        self.assertEqual([r.split("\t")[0] for r in rows], ["SRR2"])
        self.assertEqual(rows[0].split("\t")[tiler.TABLE_COLUMNS.index("hsps_merged")], "2")

    def test_a_filtered_table_read_as_input_is_not_removed_as_a_stale_output(self):
        # `--input cohort.filtered.tsv -o cohort.txt`: the input sits at the name of an
        # output this run was not asked for, and was deleted when the run finished.
        self.out.parent.mkdir(parents=True)
        table = self.out.with_name("cohort.filtered.tsv")
        text = LEX_HEADER + lex_row("SRR1", 99.0) + lex_row("SRR2", 55.5)
        table.write_text(text)
        rc, _o, err = self.run_cli("-i", str(table))
        self.assertEqual(rc, 0, err)
        self.assertEqual(self.picked(), ["SRR1", "SRR2"])
        self.assertEqual(table.read_text(), text)
        # Asked to write it there, the run is refused instead.
        rc, _o, err = self.run_cli("-i", str(table), "--filtered-table")
        self.assertEqual(rc, 2)
        self.assertIn("would overwrite the input", err)
        self.assertEqual(table.read_text(), text)

    def test_a_filtered_table_needs_an_input_that_can_be_read_twice(self):
        import os, threading
        text = (LEX_HEADER + lex_row("SRR1", 99.0)).encode()
        r, w = os.pipe()

        def feed():
            with os.fdopen(w, "wb") as f:
                f.write(text)
        t = threading.Thread(target=feed, daemon=True)
        t.start()
        try:
            rc, _o, err = self.run_cli("-i", f"/dev/fd/{r}", "--filtered-table")
        finally:
            os.close(r)
        t.join(10)
        self.assertEqual(rc, 2, err)
        self.assertIn(f"so the input cannot be a pipe (/dev/fd/{r})", err)
        self.assertEqual([p.name for p in self.out.parent.glob("*.part")], [])
        self.assertEqual(self.summary()["run"]["status"], "failed")
        # Without the table, a pipe is an input like any other.
        r, w = os.pipe()
        t = threading.Thread(target=feed, daemon=True)
        t.start()
        try:
            rc, _o, err = self.run_cli("-i", f"/dev/fd/{r}")
        finally:
            os.close(r)
        t.join(10)
        self.assertEqual((rc, self.picked()), (0, ["SRR1"]), err)

    def test_the_filtered_table_goes_where_it_is_told(self):
        named = self.tmp / "elsewhere" / "subset.tsv"
        rc, _o, err = self.run_cli("-i", self.table(), "--filtered-table", str(named))
        self.assertEqual(rc, 0, err)
        self.assertEqual(named.read_text().count("\n"), 5)
        self.assertEqual([p.name for p in self.out.parent.iterdir() if "filtered" in p.name], [])

    def test_a_filtered_table_needs_a_lexicmap_table(self):
        rc, _o, err = self.run_cli("-i", self.kmindex({"SRR1": 0.9}), "--filtered-table")
        self.assertEqual(rc, 2)
        self.assertIn("needs a LexicMap table", err)

    def test_target_keeps_one_query(self):
        path = self.write("two.tsv", LEX_HEADER + lex_row("SRR1", 90, "a") + lex_row("SRR2", 80, "b"))
        rc, _o, err = self.run_cli("-i", path)
        self.assertEqual((rc, self.picked()), (0, ["SRR1", "SRR2"]))
        self.assertIn("2 queries", err)
        rc, _o, err = self.run_cli("-i", path, "--target", "b", "--filtered-table")
        self.assertEqual((rc, self.picked()), (0, ["SRR2"]))
        self.assertEqual(self.out.with_name("cohort.filtered.tsv").read_text(),
                         LEX_HEADER + lex_row("SRR2", 80, "b"))


class TestOtherTables(Base):
    def test_any_table_with_an_accession_column_bins_on_a_named_column(self):
        path = self.write("joined.tsv", "accession\tcountry\tbest_score\n"
                                        "SRR1\tUS\t0.2\nSRR2\tKE\t0.95\nSRR3\tIN\t0.6\n")
        rc, _o, err = self.run_cli("-i", path, "--column", "best_score", "--bin", "0.5:1:5")
        self.assertEqual((rc, self.picked()), (0, ["SRR2", "SRR3"]), err)
        self.assertEqual(self.summary()["settings"]["column"], "best_score")

    def test_without_a_column_it_passes_through_in_file_order(self):
        path = self.write("joined.tsv", "accession\tcountry\nSRR2\tKE\nSRR1\tUS\nSRR2\tKE\n")
        rc, _o, err = self.run_cli("-i", path)
        self.assertEqual((rc, self.picked()), (0, ["SRR2", "SRR1"]), err)

    def test_bins_without_a_score_column_is_a_usage_error(self):
        path = self.write("joined.tsv", "accession\tcountry\nSRR2\tKE\n")
        rc, _o, err = self.run_cli("-i", path, "--bin", "0:1:5")
        self.assertEqual(rc, 2)
        self.assertIn("--column", err)

    def test_a_bare_list_passes_through(self):
        rc, _o, err = self.run_cli("-i", self.write("l.txt", "SRR9\nSRR1\nSRR9\n"))
        self.assertEqual((rc, self.picked()), (0, ["SRR9", "SRR1"]), err)

    def test_an_unrecognised_input_is_exit_1_with_the_accepted_kinds(self):
        rc, _o, err = self.run_cli("-i", self.write("x.fa", ">g\nACGT\n"))
        self.assertEqual(rc, 1)
        self.assertIn("LexicMap table", err)
        self.assertEqual(self.summary()["run"]["status"], "failed")


class TestOutputsAndExit(Base):
    def test_only_the_list_and_its_summary_are_written(self):
        rc, _o, err = self.run_cli("-i", self.kmindex({"SRR1": 0.9}))
        self.assertEqual(rc, 0, err)
        self.assertEqual(sorted(p.name for p in self.out.parent.iterdir()),
                         ["cohort.summary.json", "cohort.txt"])

    def test_the_summary_holds_bin_counts_and_no_accession(self):
        scores = {f"SRR{i:04d}": (i % 100 + 1) / 100 for i in range(2000)}
        rc, _o, err = self.run_cli("-i", self.kmindex(scores),
                                   "--bin", "0.5:1.0:300", "--bin", "0.0:0.5:5000")
        self.assertEqual(rc, 0, err)
        text = self.out.with_suffix(".summary.json").read_text()
        self.assertNotIn("SRR", text)
        self.assertLess(len(text), 4096)
        s = json.loads(text)
        self.assertEqual(list(s), ["schema", "tool", "inputs", "settings", "run", "discards",
                                   "cohort"])
        self.assertEqual(s["tool"]["name"], "stratify")
        self.assertEqual(s["cohort"]["bins"], [
            {"lo": 0.5, "hi": 1.0, "requested": 300, "available": 1020, "selected": 300},
            {"lo": 0.0, "hi": 0.5, "requested": 5000, "available": 980, "selected": 980}])
        self.assertEqual(s["discards"]["bins"]["underfilled"], 1)
        self.assertEqual((s["cohort"]["available"], s["cohort"]["selected"]), (2000, 1280))
        self.assertEqual(s["inputs"]["format"], "kmindex_json")

    def test_an_empty_selection_is_exit_1_unless_allowed(self):
        k = self.kmindex({"SRR1": 0.9})
        rc, _o, err = self.run_cli("-i", k, "--bin", "0.1:0.2:5")
        self.assertEqual(rc, 1)
        self.assertIn("--allow-empty", err)
        self.assertEqual(self.summary()["run"]["exit_code"], 1)
        rc, _o, err = self.run_cli("-i", k, "--bin", "0.1:0.2:5", "--allow-empty")
        self.assertEqual((rc, self.picked()), (0, []))

    def test_usage_errors(self):
        k = self.kmindex({"SRR1": 0.9})
        for argv in (["-i", k, "--bin", "nonsense"],
                     ["-i", k, "--bin", "0:0.6:1", "--bin", "0.5:1:1"],
                     ["-i", k, "--filtered-table", str(self.out)]):
            rc, _o, _e = self.run_cli(*argv)
            self.assertEqual(rc, 2, argv)
        rc, _o, err = self.run_cli("-i", k, "--bin", "0:0.9:1", "--bin", "0.9:1:1")
        self.assertEqual(rc, 2, "0.9 is the top score, so both bins would hold it")
        self.assertIn("overlap", err)

    def test_the_removed_interface_is_gone(self):
        for argv in (["--scores", "x"], ["--out-dir", "d"]):
            rc, _o, _e = self.run_cli("-i", self.kmindex({"SRR1": 0.9}), *argv)
            self.assertEqual(rc, 2, argv)


if __name__ == "__main__":
    unittest.main()
