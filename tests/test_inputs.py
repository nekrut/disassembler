"""Input recognition: a discovery output is identified by content, or refused."""

import gzip
import json
import tempfile
import unittest
from pathlib import Path

from disassembler import inputs

LEX_HEADER = "query\tqlen\thits\tsgenome\tsseqid\tqcovGnm\tcls\thsp\tqcovHSP\n"


def lex_row(query, genome, cov):
    return f"{query}\t300\t1\t{genome}\tc1\t{cov}\t1\t1\t{cov}\n"


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def write(self, name, text):
        p = self.tmp / name
        p.write_text(text)
        return str(p)


class TestSniff(Base):
    def test_each_kind_is_recognised_whatever_the_file_is_called(self):
        cases = {
            inputs.ACCESSION_LIST: "SRR1\nERR2\n",
            inputs.LEXICMAP_TABLE: LEX_HEADER + lex_row("g", "SRR1", 90),
            inputs.ACCESSION_TABLE: "accession\tscore\nSRR1\t0.5\n",
            inputs.KMINDEX_JSON: json.dumps({"idx": {"g": {"SRR1": 0.5}}}),
        }
        for kind, text in cases.items():
            self.assertEqual(inputs.read(self.write("dataset_1.dat", text)).kind, kind)

    def test_a_fasta_is_refused_and_the_message_lists_what_is_read(self):
        with self.assertRaises(inputs.Unrecognised) as cm:
            inputs.read(self.write("x.txt", ">gene\nACGT\n"))
        self.assertIn("LexicMap table", str(cm.exception))
        self.assertIn("kmindex JSON", str(cm.exception))

    def test_a_table_without_an_accession_column_is_refused(self):
        with self.assertRaises(inputs.Unrecognised):
            inputs.read(self.write("x.tsv", "sample\tscore\nSRR1\t0.5\n"))

    def test_a_list_with_a_two_column_line_is_refused_by_line_number(self):
        with self.assertRaises(inputs.Unrecognised) as cm:
            inputs.read(self.write("x.txt", "SRR1\nSRR2 extra\n"))
        self.assertIn("line 2", str(cm.exception))

    def test_an_empty_file_is_an_error(self):
        with self.assertRaises(ValueError):
            inputs.read(self.write("x.txt", "\n\n"))

    def test_one_empty_file_is_told_apart_from_an_empty_shard(self):
        # `walk` reads the first as an empty accession list; the second is a cut-off result.
        for text in ("", "\n\n", "# nothing selected\n"):
            with self.assertRaises(inputs.Empty):
                inputs.read(self.write("x.txt", text))
        good = self.write("a.json", json.dumps({"i": {"g": {"SRR1": 0.5}}}))
        with self.assertRaises(ValueError) as cm:
            inputs.read([good, self.write("b.json", "")])
        self.assertNotIsInstance(cm.exception, inputs.Empty)

    def test_gzip_is_read_by_magic_bytes(self):
        p = self.tmp / "list.dat"
        p.write_bytes(gzip.compress(b"SRR1\nSRR2\n"))
        self.assertEqual(inputs.read(str(p)).accessions, ["SRR1", "SRR2"])


class TestList(Base):
    def test_comments_blanks_and_duplicates(self):
        c = inputs.read(self.write("l", "# cohort\n\nSRR2\nSRR1\nSRR2\n"))
        self.assertEqual(c.accessions, ["SRR2", "SRR1"])
        self.assertIsNone(c.scores)

    def test_a_bare_header_word_is_a_one_column_table_not_an_accession(self):
        for word in ("accession", "sgenome"):
            c = inputs.read(self.write(word, f"{word}\nSRR1\nSRR2\n"))
            self.assertEqual(c.accessions, ["SRR1", "SRR2"], word)


class TestLexicmap(Base):
    def test_accessions_in_file_order_with_qcovgnm_as_the_score(self):
        text = (LEX_HEADER + lex_row("g", "SRR2", 80.5) + lex_row("g", "SRR2", 80.5)
                + lex_row("g", "SRR1", 99))
        c = inputs.read(self.write("t", text))
        self.assertEqual(c.accessions, ["SRR2", "SRR1"])
        self.assertEqual(c.scores, {"SRR2": 80.5, "SRR1": 99.0})
        self.assertEqual((c.column, c.n_rows), ("qcovGnm", 3))

    def test_several_queries_are_pooled_with_a_note_and_target_keeps_one(self):
        text = LEX_HEADER + lex_row("a", "SRR1", 90) + lex_row("b", "SRR2", 70)
        path = self.write("t", text)
        pooled = inputs.read(path)
        self.assertEqual(pooled.accessions, ["SRR1", "SRR2"])
        self.assertIn("2 queries", pooled.notes[0])
        one = inputs.read(path, target="b")
        self.assertEqual((one.accessions, one.notes), (["SRR2"], []))
        with self.assertRaises(ValueError):
            inputs.read(path, target="nope")

    def test_a_named_column_replaces_the_default_score(self):
        text = LEX_HEADER + lex_row("g", "SRR1", 90)
        c = inputs.read(self.write("t", text), column="qcovHSP")
        self.assertEqual(c.column, "qcovHSP")
        with self.assertRaises(ValueError) as cm:
            inputs.read(self.write("t2", text), column="missing")
        self.assertIn("qcovGnm", str(cm.exception))

    def test_a_short_row_and_a_non_numeric_score_name_their_line(self):
        for bad in ("g\t300\n", lex_row("g", "SRR1", "high")):
            with self.assertRaises(ValueError) as cm:
                inputs.read(self.write("t", LEX_HEADER + lex_row("g", "SRR0", 1) + bad))
            self.assertIn("line 3", str(cm.exception))

    def test_filter_keeps_the_header_and_only_the_chosen_rows(self):
        text = (LEX_HEADER + lex_row("g", "SRR1", 90) + lex_row("g", "SRR2", 80)
                + lex_row("g", "SRR1", 90))
        src, dst = self.write("t", text), self.tmp / "out.tsv"
        with open(dst, "w") as out:
            n = inputs.filter_lexicmap(src, {"SRR1"}, out)
        self.assertEqual(n, 2)
        self.assertEqual(dst.read_text(),
                         LEX_HEADER + lex_row("g", "SRR1", 90) * 2)
        self.assertEqual(inputs.read(str(dst)).accessions, ["SRR1"])


class TestAccessionTable(Base):
    def test_scores_only_when_a_column_is_named(self):
        path = self.write("t", "sample\tAccession\tbest_score\nx\tSRR1\t0.2\ny\tSRR2\t0.9\n")
        self.assertIsNone(inputs.read(path).scores)
        c = inputs.read(path, column="best_score")
        self.assertEqual(c.scores, {"SRR1": 0.2, "SRR2": 0.9})

    def test_a_repeated_accession_keeps_its_best_score(self):
        path = self.write("t", "accession\ts\nSRR1\t0.2\nSRR1\t0.7\nSRR1\t0.4\n")
        self.assertEqual(inputs.read(path, column="s").scores, {"SRR1": 0.7})


class TestKmindex(Base):
    def shard(self, name, payload):
        return self.write(name, json.dumps(payload))

    def test_best_score_per_accession_across_files_in_score_then_accession_order(self):
        a = self.shard("a", {"i1": {"g": {"SRR1": 0.2, "SRR3": 0.9, "SRR2": 0.9}}})
        b = self.shard("b", {"i2": {"g": {"SRR1": 0.6}}})
        for order in ([a, b], [b, a]):
            c = inputs.read(order)
            self.assertEqual(c.accessions, ["SRR2", "SRR3", "SRR1"])
            self.assertEqual(c.scores["SRR1"], 0.6)
        self.assertEqual(c.targets, ["g"])

    def test_a_directory_is_read_as_its_shard_files(self):
        self.shard("s1.json", {"i": {"g": {"SRR1": 0.5}}})
        self.shard("dataset_2.dat", {"i": {"g": {"SRR2": 0.7}}})
        self.write(".hidden", "not json")
        self.assertEqual(inputs.read(str(self.tmp)).accessions, ["SRR2", "SRR1"])

    def test_json_vec_hits_are_unwrapped_and_zero_scores_dropped(self):
        c = inputs.read(self.shard("a", {"i": {"g": {
            "SRR1": {"R": 0.4, "P": [1, 2]}, "SRR2": 0.0, "SRR3": "n/a"}}}))
        self.assertEqual(c.accessions, ["SRR1"])
        self.assertEqual(c.counts["non_numeric_score"], 1)

    def test_several_records_are_a_union_with_a_note_and_target_keeps_one(self):
        path = self.shard("a", {"i": {"alpha desc": {"SRR1": 0.3, "SRR2": 0.8},
                                      "beta": {"SRR1": 0.9}}})
        union = inputs.read(path)
        self.assertEqual(union.accessions, ["SRR1", "SRR2"])
        self.assertEqual(union.scores, {"SRR1": 0.9, "SRR2": 0.8})
        self.assertIn("alpha, beta", union.notes[0])
        one = inputs.read(path, target="alpha")
        self.assertEqual((one.accessions, one.notes), (["SRR2", "SRR1"], []))
        with self.assertRaises(ValueError):
            inputs.read(path, target="gamma")

    def test_the_phix_prefix_is_stripped_from_record_names(self):
        self.assertEqual(inputs.safe_target_name("phiX174_spike rest"), "spike")
        self.assertIsNone(inputs.safe_target_name("phiX174"))
        self.assertIsNone(inputs.safe_target_name("   "))
        self.assertEqual(inputs.safe_target_name("a/b"), "a_b")

    def test_a_file_that_is_not_a_result_object_is_an_error_naming_it(self):
        good = self.shard("a", {"i": {"g": {"SRR1": 0.5}}})
        bad = self.write("b", "{not json")
        with self.assertRaises(ValueError) as cm:
            inputs.read([good, bad])
        self.assertIn(bad, str(cm.exception))

    def test_all_non_numeric_hits_is_refused_not_read_as_empty(self):
        with self.assertRaises(ValueError) as cm:
            inputs.read(self.shard("a", {"i": {"g": {"SRR1": "x"}}}))
        self.assertIn("json_vec", str(cm.exception))

    def test_an_empty_result_is_an_empty_cohort(self):
        c = inputs.read(self.shard("a", {}))
        self.assertEqual((c.accessions, c.counts["empty_files"]), ([], 1))
        for payload in ({"i": {}}, {"i": {"g": {}}}):
            self.assertEqual(inputs.read(self.shard("b", payload)).accessions, [])

    def test_a_json_object_of_another_shape_is_not_a_kmindex_result(self):
        cases = {
            # The 0.1.x scores file.
            "flat": ({"SRR1": 0.9, "SRR2": 0.8}, "flat {accession: score}"),
            "list": ({"i": [{"SRR1": 0.9}]}, "holds a list"),
            "short": ({"i": {"g": 0.9}}, "'g' under 'i' holds a number"),
            "mixed": ({"i": {"g": {"SRR1": 0.9}}, "note": "x"}, "'note' holds a string"),
            # One of this suite's own summaries: its key names were read as accessions.
            "summary": ({"schema": 3, "tool": {"name": "tile", "version": "0.2.0"},
                         "inputs": {"source": {"kind": "file", "n_requested": 5}},
                         "cohort": {"tiers": {"clean_full": 10}}},
                        "summary of a disassembler tile run"),
        }
        for name, (payload, needle) in cases.items():
            with self.subTest(name), self.assertRaises(ValueError) as cm:
                inputs.read(self.shard(name, payload))
            self.assertIn(needle, str(cm.exception))
            self.assertIn(name, str(cm.exception), "the file is named")
        # Among shards too, and the good shard does not rescue it.
        good = self.shard("good", {"i": {"g": {"SRR1": 0.5}}})
        with self.assertRaises(ValueError):
            inputs.read([good, self.shard("flat2", {"SRR1": 0.9})])

    def test_other_kinds_cannot_be_given_several_at_once(self):
        a = self.write("l1", "SRR1\n")
        b = self.write("l2", "SRR2\n")
        with self.assertRaises(ValueError):
            inputs.read([a, b])


class TestDescribe(Base):
    def test_the_line_names_the_kind_and_the_count(self):
        c = inputs.read(self.write("t", LEX_HEADER + lex_row("g", "SRR1", 90)))
        line = inputs.describe(c)
        self.assertIn("LexicMap table", line)
        self.assertIn("1 accessions", line)


if __name__ == "__main__":
    unittest.main()
