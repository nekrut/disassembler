#!/usr/bin/env python3
"""The `sieve` wrapper against the real binary. `test_sieve.sh` covers the binary alone.

Classes that need the binary skip, with the reason, when none new enough is found.
"""
import contextlib
import gzip
import io
import json
import os
import random
import shutil
import tempfile
import unittest
from pathlib import Path

from disassembler import cli, resolve
from disassembler.cmd import sieve as sieve_cmd

from sievebin import sieve_or_skip

FIXTURE = Path(__file__).resolve().parent / "fixture_reconstructed.fasta"


def write_fasta(path, records):
    Path(path).write_text("".join(f">{h}\n{s}\n" for h, s in records))


def headers_of(path):
    return [l[1:] for l in Path(path).read_text().splitlines() if l.startswith(">")]


def quiet(fn, *a, **kw):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        rc = fn(*a, **kw)
    return rc, out.getvalue(), err.getvalue()


class Work(unittest.TestCase):
    def setUp(self):
        self.work = Path(tempfile.mkdtemp())
        self.rng = random.Random(11)
        self.base = "".join(self.rng.choice("ACGT") for _ in range(1500))
        self.long_base = "".join(self.rng.choice("ACGT") for _ in range(30000))

    def tearDown(self):
        shutil.rmtree(self.work, ignore_errors=True)

    def mutate(self, seq, n):
        s = list(seq)
        for pos in self.rng.sample(range(len(s)), n):
            s[pos] = self.rng.choice([b for b in "ACGT" if b != s[pos]])
        return "".join(s)


class TestReferenceRow(unittest.TestCase):
    def test_the_rows_tile_and_walk_write_are_recognised(self):
        for h in (">REFERENCE_erg11 len=1575 count=7498 type=reference\n",
                  ">REFERENCE_erg11 len=1575 type=reference\n",
                  ">REFERENCE_a|b.1 len=9 count=0 type=reference"):
            self.assertTrue(sieve_cmd.is_reference_row(h), h)

    def test_nothing_else_is(self):
        for h in (">haplotype_00001 count=76 freq=0.01014 tag=WT\n",
                  ">REFERENCE_erg11 len=1575\n",
                  ">erg11 type=reference\n",
                  ">REFERENCE_erg11 len=1575 type=referenced\n",
                  ">SRR1 cov=1.0000 pid=99.90 status=CLEAN_FULL_LENGTH\n"):
            self.assertFalse(sieve_cmd.is_reference_row(h), h)


class TestWildtypeRow(Work):
    """The wild-type row is written whatever the binary made of it."""

    WT = ">haplotype_00002 count=20 freq=0.25000 tag=WT"

    def test_the_row_tile_and_walk_write_is_recognised_and_nothing_else(self):
        for h in (self.WT + "\n", ">haplotype_00031 count=12 freq=0.00588 tag=WT"):
            self.assertTrue(sieve_cmd.is_wildtype_row(h), h)
        for h in (">haplotype_00001 count=355 freq=0.17402 tag=variant_rank_1 indels=9_10insG\n",
                  ">REFERENCE_g len=8 count=2 type=reference\n",
                  ">haplotype_00002 count=20 freq=0.25000 tag=WTX\n",
                  ">SRR1 tag=WT\n"):
            self.assertFalse(sieve_cmd.is_wildtype_row(h), h)

    def test_staging_says_where_it_is(self):
        src, dst, found = self.work / "in.fasta", self.work / "staged.fasta", []
        src.write_text(">REFERENCE_g len=4 count=3 type=reference\nACGT\n"
                       ">haplotype_00001 count=2 freq=0.66667 tag=variant_rank_1\nACGA\n"
                       f"{self.WT}\nACGT\n")
        sieve_cmd.stage_input(src, dst, None, found)
        self.assertEqual(found, [1], "counted among the staged records, the reference aside")

    def kept(self, staged, promoted, keep):
        a, b, out = self.work / "staged.fasta", self.work / "promoted.fasta", io.StringIO()
        a.write_text(staged)
        if promoted is not None:
            b.write_text(promoted)
        restored = sieve_cmd.write_kept(a, None if promoted is None else b, keep, out)
        return restored, out.getvalue()

    def test_a_promoted_row_is_written_once_and_the_output_is_the_binarys(self):
        promoted = f">a x\nACGT\n{self.WT}\nACGA\n"
        restored, text = self.kept(f">a x\nAC\ngt\n>b\nAAAA\n{self.WT}\nacga\n", promoted, {2})
        self.assertEqual((restored, text), ([], promoted))

    def test_a_row_the_binary_dropped_goes_back_in_its_place(self):
        staged = f">a\nACGT\n{self.WT}\nac\nga\n>b\nAAAA\n>c\nCCCC\n"
        restored, text = self.kept(staged, ">a\nACGT\n>c\nCCCC\n", {1})
        self.assertEqual(restored, ["haplotype_00002"])
        self.assertEqual(text, f">a\nACGT\n{self.WT}\nACGA\n>c\nCCCC\n")

    def test_it_is_written_when_nothing_was_promoted(self):
        restored, text = self.kept(f">a\nACGT\n{self.WT}\nACGA\n", None, {1})
        self.assertEqual((restored, text), (["haplotype_00002"], f"{self.WT}\nACGA\n"))

    def test_records_alike_in_header_and_sequence_are_told_apart_by_position(self):
        staged = ">a\nACGT\n>a\nACGT\n>a\nACGA\n"
        restored, text = self.kept(staged, ">a\nACGT\n>a\nACGA\n", {1})
        self.assertEqual((restored, text), (["a"], staged))

    def test_output_that_does_not_follow_the_input_is_refused(self):
        with self.assertRaises(ValueError) as cm:
            self.kept(">a\nACGT\n>b\nAAAA\n", ">b\nAAAA\n>a\nACGT\n", {0})
        self.assertIn("not in its input", str(cm.exception))


class TestStageInput(Work):
    def stage(self, text=None, data=None):
        src, dst = self.work / "in.dat", self.work / "staged.fasta"
        if data is not None:
            src.write_bytes(data)
        else:
            src.write_text(text)
        return sieve_cmd.stage_input(src, dst), dst

    def test_a_leading_reference_row_is_withheld_and_kept_verbatim(self):
        (n, n_empty, ref), dst = self.stage(
            ">REFERENCE_g len=8 count=2 type=reference\nACGT\nacgt\n>h1 count=2\nACGTACGT\n")
        self.assertEqual((n, n_empty), (1, 0))
        self.assertEqual(ref, [">REFERENCE_g len=8 count=2 type=reference\n", "ACGT\n", "acgt\n"])
        self.assertEqual(dst.read_text(), ">h1 count=2\nACGTACGT\n")

    def test_a_reference_row_further_down_is_an_ordinary_record(self):
        (n, _e, ref), dst = self.stage(
            ">h1\nACGT\n>REFERENCE_g len=4 type=reference\nACGT\n")
        self.assertEqual((n, ref), (2, None))
        self.assertIn("REFERENCE_g", dst.read_text())

    def test_bom_crlf_and_inner_whitespace_are_normalised(self):
        (n, _e, _r), dst = self.stage(data=b"\xef\xbb\xbf>r0 desc\r\nACGT  \r\nAC GT\r\n")
        self.assertEqual(n, 1)
        self.assertEqual(dst.read_text(), ">r0 desc\nACGT\nACGT\n")

    def test_gzip_is_read_by_content(self):
        (n, _e, _r), dst = self.stage(data=gzip.compress(b">r0\nACGT\n"))
        self.assertEqual((n, dst.read_text()), (1, ">r0\nACGT\n"))

    def test_text_before_the_first_header_is_refused(self):
        with self.assertRaises(ValueError) as cm:
            self.stage("; a comment\n>r0\nACGT\n")
        self.assertIn("text before the first", str(cm.exception))

    def test_records_without_sequence_are_counted(self):
        (n, n_empty, _r), _dst = self.stage(">a\nACGT\n>e1\n>b\nACGT\n>e2\n")
        self.assertEqual((n, n_empty), (4, 2))


class TestMonthOf(unittest.TestCase):
    """The wrapper's count of dated headers reads a header the way the binary does."""

    def test_the_field_after_the_first_bar_when_it_opens_with_a_date(self):
        self.assertEqual(sieve_cmd.month_of(">hCoV-19/x|2021-03-15|Europe\n"), "2021-03")
        self.assertEqual(sieve_cmd.month_of(">s1|2021-12 desc"), "2021-12")

    def test_anything_else_is_undated(self):
        for header in (">SRR1 len=90", ">a|b|2021-03-15", ">s|2021-13-01", ">s|2021-3-15",
                       ">s|21-03-15", ">s 2021-03-15", ">s|"):
            with self.subTest(header=header):
                self.assertIsNone(sieve_cmd.month_of(header))


class TestVersionFloor(Work):
    def fake(self, body):
        p = self.work / "fake_sieve"
        p.write_text("#!/bin/sh\n" + body)
        p.chmod(0o755)
        return str(p)

    def run_with(self, binary):
        src = self.work / "in.fasta"
        write_fasta(src, [("r0", self.base)])
        return quiet(sieve_cmd.sieve_run, src, self.work / "out.fasta", sieve_bin=binary)

    def test_a_binary_that_does_not_answer_version_is_too_old(self):
        # What 0.2.0 does: it ignores the flag and complains about --input.
        rc, _out, err = self.run_with(self.fake('echo "--input required" >&2; exit 1\n'))
        self.assertEqual(rc, 127)
        self.assertIn("does not answer --version", err)
        self.assertFalse((self.work / "out.fasta").exists())

    def test_an_older_version_is_named(self):
        rc, _out, err = self.run_with(self.fake('echo "kmer-diversity-sieve 0.2.9"\n'))
        self.assertEqual(rc, 127)
        self.assertIn("0.2.9", err)
        self.assertIn(".".join(map(str, resolve.MIN_SIEVE_VERSION)), err)

    def test_a_missing_binary_is_127(self):
        old = os.environ.get("PATH", "")
        os.environ["PATH"] = str(self.work)
        saved = os.environ.pop("DISASSEMBLER_SIEVE_BIN", None)
        real = resolve._repo_root
        resolve._repo_root = lambda: self.work
        try:
            rc, _out, err = self.run_with(str(self.work / "absent"))
        finally:
            resolve._repo_root = real
            os.environ["PATH"] = old
            if saved is not None:
                os.environ["DISASSEMBLER_SIEVE_BIN"] = saved
        self.assertEqual(rc, 127)
        self.assertIn("absent (given as --sieve-bin) is not an executable file", err)

    def test_a_binary_killed_by_a_signal_is_named(self):
        killer = self.fake('[ "$1" = --version ] && { echo "kmer-diversity-sieve 9.9.9"; '
                           'exit 0; }\nkill -ILL $$\n')
        rc, _out, err = self.run_with(killer)
        self.assertEqual(rc, 128 + 4)
        self.assertIn("SIGILL", err)
        self.assertIn("-march=native", err)


class WithBinary(Work):
    @classmethod
    def setUpClass(cls):
        cls.bin = sieve_or_skip()

    def run_sieve(self, records=None, out_name="out.fasta", src_bytes=None, src=None, **kw):
        if src is None:
            src = self.work / "in.fasta"
            if src_bytes is not None:
                src.write_bytes(src_bytes)
            else:
                write_fasta(src, records)
        out = self.work / out_name
        rc, log, err = quiet(sieve_cmd.sieve_run, src, out, sieve_bin=self.bin, **kw)
        return rc, out, log, err

    def summary(self, out):
        return json.loads(out.with_suffix(".summary.json").read_text())


class TestSieveRun(WithBinary):
    def test_the_fixture_is_thinned_and_headers_come_back_whole(self):
        rc, out, log, _e = self.run_sieve(src=FIXTURE)
        self.assertEqual(rc, 0, log)
        kept, given = headers_of(out), headers_of(FIXTURE)
        self.assertTrue(1 <= len(kept) < len(given), (len(kept), len(given)))
        self.assertTrue(set(kept) <= set(given))
        self.assertEqual(kept, [h for h in given if h in set(kept)], "input order is kept")

    def test_the_summary_is_schema_3_and_holds_counts_only(self):
        rc, out, _log, _e = self.run_sieve(src=FIXTURE)
        s = self.summary(out)
        self.assertEqual(list(s), ["schema", "tool", "inputs", "settings", "run", "discards",
                                   "cohort"])
        self.assertEqual(s["schema"], 3)
        self.assertEqual(s["settings"], {"threshold": 0.005, "sketch": 256, "min_len": None,
                                         "max_gap_frac": None, "month_partition": False,
                                         "dedup": True})
        self.assertEqual((s["cohort"]["dated"], s["cohort"]["months"]), (None, None))
        self.assertEqual(s["tool"]["external"][0]["name"], "kmer-diversity-sieve")
        self.assertRegex(s["tool"]["external"][0]["version"], r"^\d+\.\d+\.\d+$")
        c = s["cohort"]
        self.assertEqual(c["n_in"], len(headers_of(FIXTURE)))
        self.assertEqual(c["n_promoted"], len(headers_of(out)))
        self.assertFalse(c["reference_row"])
        self.assertEqual(s["run"]["exit_code"], 0)
        self.assertLess(out.with_suffix(".summary.json").stat().st_size, 4096)

    def test_only_the_output_and_its_summary_are_left_behind(self):
        rc, out, log, _e = self.run_sieve(src=FIXTURE)
        self.assertEqual(rc, 0, log)
        self.assertEqual(sorted(p.name for p in self.work.iterdir()),
                         ["out.fasta", "out.summary.json"])

    def test_a_gzipped_input_gives_the_same_output(self):
        gz = self.work / "in.dat"
        gz.write_bytes(gzip.compress(FIXTURE.read_bytes()))
        _rc, plain, _l, _e = self.run_sieve(src=FIXTURE, out_name="plain.fasta")
        rc, zipped, log, _e = self.run_sieve(src=gz, out_name="zipped.fasta")
        self.assertEqual(rc, 0, log)
        self.assertEqual(zipped.read_text(), plain.read_text())

    def test_exact_duplicates_keep_the_first_copy(self):
        a, b = self.mutate(self.base, 40), self.mutate(self.base, 40)
        rc, out, log, _e = self.run_sieve([("first", a), ("other", b), ("copy", a.lower())])
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), ["first", "other"])
        self.assertEqual(self.summary(out)["discards"]["records"]["exact_duplicates"], 1)

    def test_no_gate_applies_unless_asked(self):
        # Half-gapped rows, as a partial tiler row is, and a short one.
        gappy = [(f"g{i}", self.mutate(self.base, 60)[:750] + "-" * 750) for i in range(3)]
        short = [("short", self.mutate(self.base, 60)[:400])]
        rc, out, log, _e = self.run_sieve(gappy + short)
        self.assertEqual(rc, 0, log)
        self.assertEqual(len(headers_of(out)), 4)
        rc, out, log, _e = self.run_sieve(gappy + short, out_name="gap.fasta",
                                          max_gap_frac=0.05)
        self.assertEqual(headers_of(out), ["short"])
        rc, out, log, _e = self.run_sieve(gappy + short, out_name="len.fasta", min_len=1000)
        self.assertEqual(sorted(headers_of(out)), ["g0", "g1", "g2"])
        self.assertEqual(self.summary(out)["discards"]["records"]["failed_gates"], 1)

    def test_dated_headers_do_not_partition_novelty(self):
        seqs = [self.mutate(self.long_base, 1) for _ in range(6)]
        dated = [(f"s{i}|2021-{i+1:02d}-15 desc", s) for i, s in enumerate(seqs)]
        rc, out, log, _e = self.run_sieve(dated)
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), ["s0|2021-01-15 desc"])

    def test_month_partition_judges_novelty_within_each_month(self):
        seqs = [self.mutate(self.long_base, 1) for _ in range(6)]
        dated = [(f"s{i}|2021-{i // 2 + 1:02d}-15 desc", s) for i, s in enumerate(seqs)]
        rc, out, log, _e = self.run_sieve(dated + [("undated", self.mutate(self.long_base, 1))],
                                          month_partition=True)
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), ["s0|2021-01-15 desc", "s2|2021-02-15 desc",
                                           "s4|2021-03-15 desc", "undated"])
        self.assertIn("--month-partition: 6 of 7 records carry a month, 3 in all; the other 1 "
                      "share one bucket.", log)
        self.assertNotIn("--no-month-partition", log)
        s = self.summary(out)
        self.assertTrue(s["settings"]["month_partition"])
        self.assertEqual((s["cohort"]["dated"], s["cohort"]["months"]), (6, 3))

    def test_a_copy_in_another_month_survives_only_without_dedup(self):
        a = self.mutate(self.long_base, 1)
        copies = [("jan|2021-01-03", a), ("jan2|2021-01-20", a), ("feb|2021-02-03", a)]
        rc, out, log, _e = self.run_sieve(copies, month_partition=True)
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), ["jan|2021-01-03"])
        self.assertEqual(self.summary(out)["discards"]["records"]["exact_duplicates"], 2)

        rc, out, log, _e = self.run_sieve(copies, out_name="kept.fasta", month_partition=True,
                                          dedup=False)
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), ["jan|2021-01-03", "feb|2021-02-03"])
        s = self.summary(out)
        self.assertFalse(s["settings"]["dedup"])
        self.assertIsNone(s["discards"]["records"]["exact_duplicates"])
        self.assertIsNone(s["cohort"]["n_unique"])
        self.assertNotIn("exact duplicates", log)

    def test_no_dedup_alone_changes_only_the_accounting(self):
        _rc, plain, _l, _e = self.run_sieve(src=FIXTURE, out_name="plain.fasta")
        rc, out, log, _e = self.run_sieve(src=FIXTURE, dedup=False)
        self.assertEqual(rc, 0, log)
        self.assertEqual(out.read_text(), plain.read_text())
        self.assertIsNone(self.summary(out)["discards"]["records"]["exact_duplicates"])
        self.assertIsNotNone(self.summary(plain)["discards"]["records"]["exact_duplicates"])

    def test_month_partition_on_undated_headers_says_it_changes_nothing(self):
        _rc, plain, _l, _e = self.run_sieve(src=FIXTURE, out_name="plain.fasta")
        rc, out, log, err = self.run_sieve(src=FIXTURE, month_partition=True)
        self.assertEqual(rc, 0, log)
        self.assertEqual(out.read_text(), plain.read_text())
        self.assertIn("[warn] --month-partition: no header carries a month", err)
        s = self.summary(out)
        self.assertEqual((s["cohort"]["dated"], s["cohort"]["months"]), (0, 0))

    def test_a_long_header_survives_intact(self):
        long_hdr = "acc1 " + "indels=" + ",".join(f"{i}_{i+1}insA" for i in range(40))
        self.assertGreater(len(long_hdr), 255)
        rc, out, log, _e = self.run_sieve([(long_hdr, self.base)])
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), [long_hdr])

    def test_two_records_sharing_a_header_are_not_over_emitted(self):
        a = self.mutate(self.long_base, 1)
        rc, out, log, _e = self.run_sieve([("same", a), ("same", self.mutate(a, 1))])
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), ["same"])

    def test_glob_characters_and_sibling_files_are_safe(self):
        (self.work / "out.rank0.fasta").write_text(">keep\nACGT\n")
        records = [(f"r{i}", self.mutate(self.base, 40)) for i in range(5)]
        rc, out, log, _e = self.run_sieve(records, out_name="cohort[v2].fasta")
        self.assertEqual(rc, 0, log)
        self.assertEqual(len(headers_of(out)), 5)
        self.assertEqual((self.work / "out.rank0.fasta").read_text(), ">keep\nACGT\n")
        self.assertEqual([f.name for f in self.work.glob(".sieve_*")], [])

    def test_nothing_promoted_is_exit_1_and_the_previous_output_is_kept(self):
        out = self.work / "out.fasta"
        out.write_text(">sentinel\nACGT\n")
        records = [(f"r{i}", self.mutate(self.base, 40)) for i in range(5)]
        rc, out, _log, err = self.run_sieve(records, min_len=5000)
        self.assertEqual(rc, 1)
        self.assertEqual(out.read_text(), ">sentinel\nACGT\n")
        self.assertIn("--min-len", err)
        self.assertIn("--allow-empty", err)
        s = self.summary(out)
        self.assertEqual((s["run"]["status"], s["run"]["exit_code"]), ("failed", 1))

    def test_allow_empty_writes_the_empty_result_and_exits_0(self):
        records = [(f"r{i}", self.mutate(self.base, 40)) for i in range(5)]
        rc, out, log, _e = self.run_sieve(records, min_len=5000, allow_empty=True)
        self.assertEqual(rc, 0, log)
        self.assertEqual(out.read_text(), "")
        self.assertEqual(self.summary(out)["cohort"]["n_promoted"], 0)

    def test_an_unwritable_output_directory_says_so(self):
        if os.geteuid() == 0:
            self.skipTest("root writes anywhere")
        ro = self.work / "ro"
        ro.mkdir()
        src = self.work / "in.fasta"
        write_fasta(src, [("r0", self.base)])
        ro.chmod(0o500)
        try:
            rc, _out, err = quiet(sieve_cmd.sieve_run, src, ro / "out.fasta",
                                  sieve_bin=self.bin)
        finally:
            ro.chmod(0o700)
        self.assertEqual(rc, 1)
        self.assertIn("output directory", err)

    def test_a_directory_as_the_output_is_a_usage_error(self):
        src = self.work / "in.fasta"
        write_fasta(src, [("r0", self.base)])
        rc, _out, err = quiet(sieve_cmd.sieve_run, src, self.work, sieve_bin=self.bin)
        self.assertEqual(rc, 2)
        self.assertIn("must name a file", err)


class TestReferenceRowThroughTheSieve(WithBinary):
    """D22: the reference row is passed through and never absorbs a real row."""

    def alignment(self):
        ref = self.base
        variants = [self.mutate(ref, 40) for _ in range(3)]
        rows = [("REFERENCE_gene len=1500 count=80 type=reference", ref),
                ("haplotype_00001 count=50 freq=0.62500 tag=variant_rank_1", variants[0]),
                ("haplotype_00002 count=20 freq=0.25000 tag=WT", ref),
                ("haplotype_00003 count=9 freq=0.11250 tag=variant_rank_3", variants[1]),
                ("haplotype_00004 count=1 freq=0.01250 tag=variant_rank_4", variants[2])]
        return rows

    def test_the_reference_comes_out_first_and_the_wild_type_survives(self):
        rows = self.alignment()
        rc, out, log, _e = self.run_sieve(rows)
        self.assertEqual(rc, 0, log)
        got = headers_of(out)
        self.assertEqual(got[0], rows[0][0])
        self.assertIn("haplotype_00002 count=20 freq=0.25000 tag=WT", got)
        self.assertEqual(len(got), 5)
        lines = out.read_text().splitlines()
        self.assertEqual(lines[1], rows[0][1], "the reference sequence is untouched")

    def test_the_reference_is_not_counted_as_a_record(self):
        rc, out, _log, _e = self.run_sieve(self.alignment())
        c = self.summary(out)["cohort"]
        self.assertEqual((c["n_in"], c["n_promoted"], c["reference_row"]), (4, 4, True))

    def test_a_row_near_the_reference_is_still_judged_only_against_real_rows(self):
        # One SNV from the reference in 30 kb would be absorbed if the reference were sieved.
        ref = self.long_base
        rows = [("REFERENCE_g len=30000 count=1 type=reference", ref),
                ("haplotype_00001 count=1 freq=1.00000 tag=variant_rank_1",
                 self.mutate(ref, 1))]
        rc, out, log, _e = self.run_sieve(rows)
        self.assertEqual(rc, 0, log)
        self.assertEqual(len(headers_of(out)), 2)

    def test_a_reference_row_alone_is_an_empty_result(self):
        rows = self.alignment()[:1]
        rc, _out, _log, err = self.run_sieve(rows)
        self.assertEqual(rc, 1)
        self.assertIn("no records", err)
        rc, out, _log, _e = self.run_sieve(rows, out_name="ok.fasta", allow_empty=True)
        self.assertEqual(rc, 0)
        self.assertEqual(headers_of(out), [rows[0][0]])


class TestWildtypeThroughTheSieve(WithBinary):
    """The wild-type row survives the two ways the sieve has of dropping it."""

    REF = "REFERENCE_g len={n} count=9 type=reference"
    WT = "haplotype_00002 count=3 freq=0.33333 tag=WT"

    def test_a_row_that_differs_from_it_by_an_insertion_does_not_take_its_place(self):
        # An insertion has no column, so the more frequent haplotype's row is the wild type's.
        ref = self.base
        rows = [(self.REF.format(n=1500), ref),
                ("haplotype_00001 count=6 freq=0.66667 tag=variant_rank_1 indels=700_701insG",
                 ref),
                (self.WT, ref),
                ("haplotype_00003 count=1 freq=0.11111 tag=variant_rank_3", self.mutate(ref, 40))]
        rc, out, log, _e = self.run_sieve(rows)
        self.assertEqual(rc, 0, log)
        self.assertEqual(headers_of(out), [h for h, _ in rows], "every row, in input order")
        self.assertEqual(out.read_text().splitlines()[5], ref)
        self.assertIn("the wild-type row (haplotype_00002) was not promoted: kept", log)
        self.assertIn("3 -> 3 records (1 exact duplicates, 0 failed a gate, the wild-type row "
                      "kept)", log)
        s = self.summary(out)
        self.assertEqual(s["discards"]["records"]["exact_duplicates"], 1, "the sieve's verdict")
        self.assertEqual((s["cohort"]["n_promoted"], s["cohort"]["wildtype_restored"],
                          s["run"]["n_ok"]), (2, 1, 3))

    def test_a_near_duplicate_ahead_of_it_does_not_absorb_it(self):
        # One SNV in 30 kb is well inside the threshold.
        ref = self.long_base
        rows = [(self.REF.format(n=30000), ref),
                ("haplotype_00001 count=6 freq=0.66667 tag=variant_rank_1", self.mutate(ref, 1)),
                (self.WT, ref),
                ("haplotype_00003 count=1 freq=0.11111 tag=variant_rank_3", self.mutate(ref, 1))]
        rc, out, log, _e = self.run_sieve(rows)
        self.assertEqual(rc, 0, log)
        # Two of three rows kept, and the reference row says so: its count=9 no longer holds.
        marked = rows[0][0].replace(" type=", " sieved=2/3 type=")
        self.assertEqual(headers_of(out), [marked, rows[1][0], rows[2][0]])
        s = self.summary(out)
        self.assertEqual(s["discards"]["records"]["not_promoted"], 2)
        self.assertEqual((s["cohort"]["n_promoted"], s["cohort"]["wildtype_restored"],
                          s["run"]["n_ok"]), (1, 1, 2))

    def test_a_promoted_wild_type_changes_nothing(self):
        ref = self.base
        rows = [("haplotype_00001 count=6 freq=0.66667 tag=variant_rank_1", self.mutate(ref, 40)),
                (self.WT, ref.lower()),
                ("haplotype_00003 count=1 freq=0.11111 tag=variant_rank_3", ref)]
        rc, out, log, _e = self.run_sieve(rows)
        self.assertEqual(rc, 0, log)
        self.assertNotIn("wild-type", log)
        self.assertEqual(out.read_text(), f">{rows[0][0]}\n{rows[0][1]}\n>{self.WT}\n{ref}\n")
        self.assertEqual(self.summary(out)["cohort"]["wildtype_restored"], 0)
        # The same rows with no wild type among them go the binary's own way.
        plain = [(h.replace("tag=WT", "tag=variant_rank_2"), q) for h, q in rows]
        rc, other, _log, _e = self.run_sieve(plain, out_name="plain.fasta")
        self.assertEqual(other.read_text(), out.read_text().replace("tag=WT", "tag=variant_rank_2"))
        self.assertIsNone(self.summary(other)["cohort"]["wildtype_restored"])

    def test_it_is_a_result_when_no_other_row_passes_a_gate(self):
        rows = [(self.REF.format(n=1500), self.base), (self.WT, self.base),
                ("haplotype_00003 count=1 freq=0.11111 tag=variant_rank_3",
                 self.mutate(self.base, 40))]
        rc, out, log, err = self.run_sieve(rows, min_len=2000)
        self.assertEqual(rc, 0, log + err)
        self.assertEqual(headers_of(out),
                         [rows[0][0].replace(" type=", " sieved=1/2 type="), self.WT])
        s = self.summary(out)
        self.assertEqual((s["discards"]["records"]["failed_gates"], s["run"]["n_ok"]), (2, 1))

    def test_an_uncollapsed_alignment_is_warned_about_and_cannot_be_merged_after(self):
        # One row per accession: no tag=WT row to keep, and no count to show what was lost.
        ref = self.long_base
        status = "cov=1.0000 pid=99.99 status=CLEAN_FULL_LENGTH"
        rows = [("REFERENCE_g len=30000 type=reference", ref),
                (f"SRR1 {status}", self.mutate(ref, 1)), (f"SRR2 {status}", ref),
                (f"SRR3 {status}", self.mutate(ref, 1))]
        rc, out, log, err = self.run_sieve(rows)
        self.assertEqual(rc, 0, log + err)
        self.assertIn("[warn] the input is an uncollapsed alignment", err)
        self.assertIn("Merge first (disassembler merge), then sieve.", err)
        marked = "REFERENCE_g len=30000 sieved=1/3 type=reference"
        self.assertEqual(headers_of(out), [marked, rows[1][0]])
        rc, _log, err = quiet(cli.main, ["merge", "-i", str(out), "-o", str(self.work / "m.fasta")])
        self.assertEqual(rc, 1)
        self.assertIn("a sieve has thinned it (1 of 3 rows kept)", err)
        self.assertFalse((self.work / "m.fasta").exists())
        # Sieved again, it still counts from the rows the first pass read.
        rc, again, _log, _err = self.run_sieve(src=out, out_name="again.fasta")
        self.assertEqual(headers_of(again), [marked, rows[1][0]])
        # A collapsed alignment is the right thing to sieve, and is not warned about.
        collapsed = [(self.REF.format(n=30000), ref), (self.WT, ref)]
        rc, _out, _log, err = self.run_sieve(collapsed, out_name="c.fasta")
        self.assertEqual((rc, err), (0, ""))


class TestCli(WithBinary):
    def test_the_subcommand_runs_and_ref_is_gone(self):
        os.environ["DISASSEMBLER_SIEVE_BIN"] = self.bin
        out = self.work / "o.fasta"
        rc, log, _e = quiet(cli.main, ["sieve", "-i", str(FIXTURE), "-o", str(out)])
        self.assertEqual(rc, 0, log)
        self.assertTrue(out.is_file())
        with self.assertRaises(SystemExit) as cm, contextlib.redirect_stderr(io.StringIO()):
            cli.main(["sieve", "-i", str(FIXTURE), "-o", str(out), "--ref", str(FIXTURE)])
        self.assertEqual(cm.exception.code, 2)

    def test_the_two_partition_flags_reach_the_binary(self):
        os.environ["DISASSEMBLER_SIEVE_BIN"] = self.bin
        out = self.work / "o.fasta"
        rc, log, _e = quiet(cli.main, ["sieve", "-i", str(FIXTURE), "-o", str(out)])
        self.assertEqual(rc, 0, log)
        self.assertIn(" --no-month-partition --dedup --emit-by-record ", log)
        rc, log, _e = quiet(cli.main, ["sieve", "-i", str(FIXTURE), "-o", str(out),
                                       "--month-partition", "--no-dedup"])
        self.assertEqual(rc, 0, log)
        self.assertNotIn("--no-month-partition", log)
        self.assertNotIn("--dedup", log)
        settings = json.loads(out.with_suffix(".summary.json").read_text())["settings"]
        self.assertEqual((settings["month_partition"], settings["dedup"]), (True, False))


if __name__ == "__main__":
    unittest.main()
