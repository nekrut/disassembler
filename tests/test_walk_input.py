#!/usr/bin/env python3
"""`disassembler walk` recognises its accession input and hands the walker a bare list.

The layer replaces the process with the walker, so each case runs the command line as a
subprocess against a stand-in binary that records what it was given.
"""
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from disassembler import __version__
from disassembler.cmd import walker as walk

REPO_ROOT = Path(__file__).resolve().parents[1]
REAL_WALKER = REPO_ROOT / "walker" / "target" / "release" / "logan-walker"

# Records its arguments, the two variables the layer sets, and the list it was pointed at.
STUB = r"""#!/bin/sh
if [ "$1" = "--version" ]; then echo "logan-walker 9.9.9"; exit 0; fi
{
  printf 'version=%s\n' "$DISASSEMBLER_VERSION"
  printf 'origin=%s\n' "$(printf '%s' "$DISASSEMBLER_WALK_INPUT" | tr '\n' '|')"
  for a in "$@"; do printf 'arg=%s\n' "$a"; done
} > "$STUB_DIR/seen"
while [ $# -gt 0 ]; do
  if [ "$1" = "--input" ]; then cat "$2" > "$STUB_DIR/list"; fi
  shift
done
exit 7
"""

LEXICMAP = ("query\tqlen\thits\tsgenome\tsseqid\tqcovGnm\thsp\tqcovHSP\n"
            "g\t90\t2\tSRR2\tc1\t80.0\t1\t80.0\n"
            "g\t90\t2\tSRR1\tc9\t99.5\t1\t99.5\n"
            "g\t90\t2\tSRR2\tc2\t85.0\t1\t85.0\n")


class TestTakeFlag(unittest.TestCase):
    def test_both_forms_are_taken_and_the_rest_keeps_its_order(self):
        values, rest, at = walk.take_flag(
            ["--ref", "q.fa", "-i", "a.json", "-o", "x.fasta", "--input=b.json", "--alts"],
            walk.INPUT_FLAGS)
        self.assertEqual(values, ["a.json", "b.json"])
        self.assertEqual(rest, ["--ref", "q.fa", "-o", "x.fasta", "--alts"])
        self.assertEqual(at, 2)

    def test_every_spelling_the_walker_takes(self):
        for flag in ("--input", "-i", "-l", "--accession-list"):
            with self.subTest(flag=flag):
                self.assertEqual(walk.take_flag([flag, "t"], walk.INPUT_FLAGS)[0], ["t"])

    def test_an_equals_sign_belongs_to_long_flags_only(self):
        # The walker reads `-i=x` as an unknown flag, so this layer leaves it for the walker.
        values, rest, at = walk.take_flag(["-i=x", "--inputs=y"], walk.INPUT_FLAGS)
        self.assertEqual((values, rest, at), ([], ["-i=x", "--inputs=y"], None))

    def test_a_flag_that_ends_the_line_is_an_error(self):
        with self.assertRaises(ValueError):
            walk.take_flag(["-o", "x", "--input"], walk.INPUT_FLAGS)


class WalkCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.stub = self.dir / "logan-walker"
        self.stub.write_text(STUB)
        self.stub.chmod(0o755)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, name, text):
        p = self.dir / name
        p.write_text(text)
        return str(p)

    def walk(self, *argv, stdin=None, binary=None):
        env = dict(os.environ, STUB_DIR=str(self.dir), PYTHONPATH=str(REPO_ROOT / "src"))
        env.pop("DISASSEMBLER_WALKER_BIN", None)
        return subprocess.run(
            [sys.executable, "-m", "disassembler", "walk", "--walker-bin",
             str(binary or self.stub), *argv],
            env=env, input=stdin, capture_output=True, text=True, cwd=self.dir)

    def seen(self):
        lines = (self.dir / "seen").read_text().splitlines()
        return {"args": [l[4:] for l in lines if l.startswith("arg=")],
                "version": next(l[8:] for l in lines if l.startswith("version=")),
                "origin": next(l[7:] for l in lines if l.startswith("origin="))}

    def handed(self):
        return (self.dir / "list").read_text().split()


class TestHandover(WalkCase):
    def test_a_bare_list_reaches_the_walker_untouched(self):
        path = self.write("list.txt", "# cohort\nSRR1\n\nsrr2\n")
        r = self.walk("-l", path, "--ref", "q.fa", "-o", "x.fasta")
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual(self.seen()["args"], ["-l", path, "--ref", "q.fa", "-o", "x.fasta"])
        self.assertEqual(self.seen()["origin"], "")
        self.assertIn("accession list", r.stderr)
        self.assertIn("2 accessions", r.stderr)

    def test_a_lexicmap_table_becomes_a_list_by_score(self):
        path = self.write("hits.tsv", LEXICMAP)
        r = self.walk("--ref", "q.fa", "--input", path, "-o", "x.fasta", "--alts")
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual(self.handed(), ["SRR1", "SRR2"])
        args = self.seen()["args"]
        self.assertEqual(args[:3], ["--ref", "q.fa", "--input"])
        self.assertRegex(args[3], r"^/dev/fd/\d+$")
        self.assertEqual(args[4:], ["-o", "x.fasta", "--alts"])
        self.assertEqual(self.seen()["origin"], path)
        self.assertIn("LexicMap table", r.stderr)
        self.assertIn("3 rows, 2 accessions", r.stderr)
        self.assertEqual(sorted(p.name for p in self.dir.iterdir()),
                         ["hits.tsv", "list", "logan-walker", "seen"],
                         "the layer leaves nothing of its own on disk")

    def test_the_equals_form_and_a_gzipped_table(self):
        path = self.dir / "hits.tsv.gz"
        path.write_bytes(gzip.compress(LEXICMAP.encode()))
        r = self.walk(f"--accession-list={path}", "-o", "x.fasta")
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual(self.handed(), ["SRR1", "SRR2"])

    def test_a_table_with_an_accession_column_keeps_file_order(self):
        path = self.write("acc.tsv", "accession\tstatus\nSRR9\tok\nSRR3\tok\nSRR9\tok\n")
        r = self.walk("-i", path, "-o", "x.fasta")
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual(self.handed(), ["SRR9", "SRR3"])

    def test_kmindex_shards_are_merged_and_several_records_are_a_warned_union(self):
        a = self.write("a.json", json.dumps({"idx": {"geneA": {"SRR1": 0.4, "SRR2": 0.9}}}))
        b = self.write("b.json", json.dumps({"idx": {"geneB": {"SRR3": 0.7, "SRR1": 0.5}}}))
        r = self.walk("--input", a, "--input", b, "-o", "x.fasta")
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual(self.handed(), ["SRR2", "SRR3", "SRR1"])
        self.assertEqual(self.seen()["origin"], f"{a}|{b}")
        self.assertEqual(self.seen()["args"].count("--input"), 1)
        self.assertIn("2 records (geneA, geneB)", r.stderr)
        self.assertIn("stratify --target", r.stderr)

    def test_a_directory_of_shards(self):
        shards = self.dir / "shards"
        shards.mkdir()
        (shards / "0.json").write_text(json.dumps({"idx": {"g": {"SRR1": 0.4}}}))
        (shards / "1.json").write_text(json.dumps({"idx": {"g": {"SRR2": 0.9}}}))
        r = self.walk("--input", str(shards), "-o", "x.fasta")
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual(self.handed(), ["SRR2", "SRR1"])
        self.assertEqual(self.seen()["origin"], str(shards))

    def test_standard_input(self):
        r = self.walk("--input", "-", "-o", "x.fasta", stdin=LEXICMAP)
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual(self.handed(), ["SRR1", "SRR2"])
        self.assertEqual(self.seen()["origin"], "-")

    def test_the_package_version_is_exported(self):
        self.walk("-a", "SRR1", "-o", "x.fasta")
        self.assertEqual(self.seen()["version"], __version__)
        self.assertEqual(self.seen()["args"], ["-a", "SRR1", "-o", "x.fasta"])


class TestEmptyCohort(WalkCase):
    """An input that names no accession is an empty list for the walker to judge by its own
    --allow-empty. Refusing it here left `stratify --allow-empty` with nothing to feed."""

    def handed_nothing(self, r, origin):
        self.assertEqual(r.returncode, 7, r.stderr)
        self.assertEqual((self.dir / "list").read_text(), "")
        self.assertEqual(self.seen()["origin"], origin)
        self.assertIn("0 accessions", r.stderr)

    def test_an_empty_list(self):
        for text in ("", "# nothing was selected\n\n"):
            with self.subTest(text=text):
                path = self.write("list.txt", text)
                self.handed_nothing(self.walk("--input", path, "-o", "y.fasta", "--allow-empty"),
                                    path)
                self.assertEqual(self.seen()["args"][-3:], ["-o", "y.fasta", "--allow-empty"])

    def test_an_empty_standard_input(self):
        self.handed_nothing(self.walk("--input", "-", "-o", "y.fasta", stdin=""), "-")

    def test_a_discovery_output_with_no_hits(self):
        for name, text in (("acc.tsv", "accession\tstatus\n"),
                           ("hits.tsv", LEXICMAP.splitlines(keepends=True)[0]),
                           ("km.json", json.dumps({"index": {"gene": {}}}))):
            with self.subTest(name=name):
                path = self.write(name, text)
                self.handed_nothing(self.walk("--input", path, "-o", "y.fasta"), path)


class TestRefusals(WalkCase):
    def refused(self, r, needle):
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn(needle, r.stderr)
        self.assertFalse((self.dir / "seen").exists(), "the walker must not have been run")

    def test_an_input_of_no_known_kind(self):
        path = self.write("x.fasta", ">ref\nACGT\n")
        self.refused(self.walk("--input", path, "-o", "y.fasta"), "not recognised")

    def test_a_missing_input(self):
        self.refused(self.walk("--input", str(self.dir / "nope.tsv"), "-o", "y.fasta"),
                     "nope.tsv")

    def test_a_table_value_that_cannot_be_an_accession(self):
        path = self.write("acc.tsv", "accession\nSRR1\n../../etc/passwd\n")
        self.refused(self.walk("--input", path, "-o", "y.fasta"), "not usable accessions")

    def test_a_json_object_that_is_not_a_kmindex_result(self):
        path = self.write("scores.json", json.dumps({"SRR1": 0.9, "SRR2": 0.8}))
        self.refused(self.walk("--input", path, "-o", "y.fasta"), "not a kmindex result")

    def test_two_tables_are_not_read_together(self):
        a = self.write("a.tsv", LEXICMAP)
        b = self.write("b.tsv", LEXICMAP)
        self.refused(self.walk("--input", a, "--input", b, "-o", "y.fasta"),
                     "several inputs are only read together")

    def test_an_input_flag_with_no_value_is_left_for_the_walker_to_report(self):
        r = self.walk("-o", "x.fasta", "--input")
        self.assertEqual(r.returncode, 7)
        self.assertEqual(self.seen()["args"], ["-o", "x.fasta", "--input"])

    def test_help_does_not_read_the_input(self):
        r = self.walk("--input", str(self.dir / "nope.tsv"), "--help")
        self.assertEqual(r.returncode, 7)
        self.assertEqual(self.seen()["args"][-1], "--help")


@unittest.skipUnless(REAL_WALKER.is_file(), "walker/target/release/logan-walker is not built")
class TestAgainstTheWalker(WalkCase):
    """The handover as the real binary reads it, with no network: every accession misses an
    empty cache, and the accession table shows what the walker was given."""

    def setUp(self):
        super().setUp()
        help_text = subprocess.run([str(REAL_WALKER), "--help"], capture_output=True,
                                   text=True).stdout
        if "--accession-table" not in help_text:
            self.skipTest("the built walker predates the accession table")
        (self.dir / "cache").mkdir()

    def fetch(self, *argv):
        return self.walk("--fetch-only", "--offline", "--unitigs-cache",
                         str(self.dir / "cache"), *argv, binary=REAL_WALKER)

    def test_the_walker_reads_the_resolved_list(self):
        path = self.write("hits.tsv", LEXICMAP)
        r = self.fetch("--input", path, "-o", str(self.dir / "f.summary.json"),
                       "--accession-table")
        self.assertEqual(r.returncode, 3, r.stderr)
        rows = (self.dir / "f.accessions.tsv").read_text().splitlines()
        self.assertEqual([row.split("\t")[0] for row in rows[1:]], ["SRR1", "SRR2"])
        summary = json.loads((self.dir / "f.summary.json").read_text())
        self.assertEqual(summary["tool"]["name"], "walk")
        self.assertEqual(summary["tool"]["disassembler"], __version__)
        self.assertEqual(summary["inputs"]["source"]["n_requested"], 2)
        self.assertNotIn("/dev/fd", r.stderr)

    def test_a_list_saved_by_a_windows_editor_is_read_as_the_front_end_counted_it(self):
        # A bare list reaches the binary untouched, so both have to read these the same way.
        for name, data in (("bom.txt", b"\xef\xbb\xbfSRR1\r\nSRR2\r\n"),
                           ("cr.txt", b"SRR1\rSRR2\r")):
            (self.dir / name).write_bytes(data)
            r = self.fetch("--input", name, "-o", str(self.dir / "f.summary.json"),
                           "--accession-table")
            self.assertEqual(r.returncode, 3, r.stderr)
            self.assertIn("2 accessions", r.stderr)
            self.assertNotIn("not a usable accession", r.stderr)
            rows = (self.dir / "f.accessions.tsv").read_text().splitlines()
            self.assertEqual([row.split("\t")[0] for row in rows[1:]], ["SRR1", "SRR2"], name)

    def test_an_empty_cohort_is_an_empty_alignment(self):
        ref = "ATGGCTGAAAAACTGGGTACCTTCCAGGATATCCGTGTGGCTGAAAAACTGGGTACCTTCTAA"
        self.write("q.fa", f">gene\n{ref}\n")
        ga = self.dir / "GraphAligner"
        ga.write_text('#!/bin/sh\necho "GraphAligner bioconda 1.0.17b-"\n')
        ga.chmod(0o755)
        empty = self.write("list.txt", "")

        def walk(*extra):
            return self.walk("--input", empty, "--ref", "q.fa", "-o", "x.fasta", "--offline",
                             "--unitigs-cache", "cache", "--graphaligner", str(ga),
                             "--scratch-dir", str(self.dir), *extra, binary=REAL_WALKER)

        r = walk()
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn("no accessions were given", r.stderr)
        self.assertIn("--allow-empty", r.stderr)
        self.assertNotIn("/dev/fd", r.stderr)
        r = walk("--allow-empty")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual((self.dir / "x.fasta").read_text(),
                         f">REFERENCE_gene len=63 count=0 type=reference\n{ref}\n")
        run = json.loads((self.dir / "x.summary.json").read_text())
        self.assertEqual((run["run"]["status"], run["run"]["exit_code"], run["run"]["n_ok"]),
                         ("failed", 0, 0))
        self.assertEqual(run["inputs"]["source"]["n_requested"], 0)

    def test_an_output_named_after_o_may_not_replace_the_table_that_was_read(self):
        path = self.write("f.accessions.tsv", "accession\tstatus\nSRR1\tok\n")
        r = self.fetch("--input", path, "-o", str(self.dir / "f.summary.json"),
                       "--accession-table")
        self.assertEqual(r.returncode, 2, r.stderr)
        self.assertIn("would overwrite the input", r.stderr)
        self.assertIn("disassembler walk: error: ", r.stderr)
        self.assertEqual(Path(path).read_text(), "accession\tstatus\nSRR1\tok\n")


if __name__ == "__main__":
    unittest.main()
