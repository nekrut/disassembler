#!/usr/bin/env python3
"""`disassembler merge`: the alignments of several `tile` or `walk` runs, collapsed as one.

The claim under test is byte identity: the uncollapsed alignments of a cohort's pieces, given
in the cohort's order, merge to exactly what one run over the whole cohort writes. For `tile`
that is checked by running it; for `walk` by fixtures the walker's own test suite generates
and compares (`walker/tests/cli.rs`, `the_merge_fixtures_are_what_the_walker_writes`).
"""
import contextlib
import gzip
import io
import json
import os
import random
import shutil
import sys
import tempfile
import threading
import unittest
from collections import Counter
from pathlib import Path

from disassembler import alignment, cli

REPO_ROOT = Path(__file__).resolve().parent.parent
GOLDEN = REPO_ROOT / "bench" / "golden" / "default"
WALKED = REPO_ROOT / "tests" / "fixtures" / "merge"

CDS60 = "ATG" + "GCTGAAAAACCCGGTTTCCATGACATCAGCCTGTGGCGTACCGTACAGAACTAC" + "TAA"


def sub(i, base):
    assert CDS60[i] != base
    return CDS60, CDS60[:i] + base + CDS60[i + 1:]


def ins(after, bases):
    return (CDS60[:after + 1] + "-" * len(bases) + CDS60[after + 1:],
            CDS60[:after + 1] + bases + CDS60[after + 1:])


# (qseq, sseq, last reference position covered) of one full-length HSP, by what it carries.
KINDS = {
    "WT": (CDS60, CDS60, 60),
    "A": (*sub(20, "T"), 60),
    "B": (*sub(35, "A"), 60),
    "C": (*sub(44, "T"), 60),
    "INS": (*ins(29, "GCA"), 60),                                   # row identical to WT's
    "DEL": (CDS60, CDS60[:30] + "-" * 6 + CDS60[36:], 60),
    "EDGE": (*ins(4, "T"), 60),                                     # untrusted: joins WT
    "PART": (CDS60[:36], CDS60[:36], 36),                           # 60% covered: tier 2
    "STOP": (CDS60, CDS60[:12] + "TAA" + CDS60[15:], 60),           # flagged
}

# `A` is the commonest, so the wild type is not; `B`, the wild type and `C` tie three ways,
# and the insertion and the deletion tie below them.
COHORT = ["A1", "B1", "WT1", "INS1", "C1", "EDGE1", "PART1", "A2", "STOP1", "B2", "DEL1",
          "C2", "A3"]
SHARDS = [COHORT[:4], COHORT[4:9], COHORT[9:]]
N_CLEAN = 11


def table(accessions):
    lines = ["sgenome\tpident\tqcovHSP\tqstart\tqend\tqseq\tsseq"]
    for acc in accessions:
        qseq, sseq, end = KINDS[acc.rstrip("0123456789")]
        lines.append(f"{acc}\t99.0\t{end / 0.6:.1f}\t1\t{end}\t{qseq}\t{sseq}")
    return "\n".join(lines) + "\n"


def main(argv, stdin=None):
    """`(exit code, stdout, stderr)` of the command line, run in this process."""
    out, err = io.StringIO(), io.StringIO()
    old = sys.stdin
    if stdin is not None:
        sys.stdin = io.TextIOWrapper(io.BytesIO(stdin))
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                rc = cli.main(argv)
            except SystemExit as e:
                rc = e.code
    finally:
        sys.stdin = old
    return rc, out.getvalue(), err.getvalue()


def rows_of(path):
    """`[(header, row)]` of an alignment, the reference row included."""
    with open(path, encoding="utf-8") as fh:
        return list(alignment.records(fh))


def counted(path):
    """What a collapsed alignment says, whatever order it says it in."""
    out = Counter()
    for header, row in rows_of(path)[1:]:
        count, indels = alignment.parse_haplotype(header)
        out[(row, indels)] += count
    return out


def ids_of(path):
    lines = Path(path).read_text().splitlines()
    cols = lines[0].split("\t")
    a, h = cols.index("accession"), cols.index("haplotype_id")
    return {c[a]: c[h] for c in (ln.split("\t") for ln in lines[1:])}


class Work(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        (self.dir / "ref.fasta").write_text(f">cds60\n{CDS60}\n")

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def write(self, name, text):
        p = self.dir / name
        p.write_text(text)
        return str(p)

    def tile(self, name, accessions, *flags):
        """Tile `accessions` to `<name>.fasta`; returns that path."""
        out = self.dir / f"{name}.fasta"
        rc, _, err = main(["tile", "--ref", str(self.dir / "ref.fasta"),
                           "-i", self.write(f"{name}.tsv", table(accessions)),
                           "-o", str(out), *flags])
        self.assertEqual(rc, 0, err)
        return str(out)

    def merge(self, inputs, name="merged", *flags, rc=0):
        out = self.dir / f"{name}.fasta"
        got, log, err = main(["merge", "-i", *inputs, "-o", str(out), *flags])
        self.assertEqual(got, rc, err)
        return str(out), log, err

    def summary(self, name="merged"):
        return json.loads((self.dir / f"{name}.summary.json").read_text())


class TestFormat(unittest.TestCase):
    def test_a_reference_row_reads_back_whatever_its_id_holds(self):
        for rid in ("gene", "NC_045512.2/21563-25384", "sp|P0DTC2|SPIKE", "two words"):
            for count in (None, 0, 7498):
                header = alignment.reference_row(rid, 60, CDS60, count).split("\n")[0][1:]
                self.assertEqual(alignment.parse_reference(header), (rid, 60, count, None))
        for not_one in ("gene len=60 type=reference", "REFERENCE_gene len=60",
                        "REFERENCE_gene len=x type=reference", "haplotype_00001 count=1"):
            self.assertIsNone(alignment.parse_reference(not_one))

    def test_a_sieve_marks_the_reference_row_of_what_it_thinned(self):
        for rid in ("gene", "two words"):
            for count in (None, 7498):
                line = alignment.reference_row(rid, 60, CDS60, count).split("\n")[0] + "\n"
                # Nothing dropped: the alignment is what its writer wrote.
                self.assertEqual(alignment.sieved_header(line, 283, 283), line)
                marked = alignment.sieved_header(line, 256, 283)
                self.assertEqual(alignment.parse_reference(marked[1:-1]),
                                 (rid, 60, count, (256, 283)))
                self.assertTrue(marked.endswith(" sieved=256/283 type=reference\n"))
                self.assertTrue(alignment.is_reference_row(marked))
                # A second pass counts from the rows the first one read, dropping or not.
                self.assertIn(" sieved=200/283 ", alignment.sieved_header(marked, 200, 256))
                self.assertIn(" sieved=256/283 ", alignment.sieved_header(marked, 256, 256))
        # A reference row this suite did not write is passed through as it is.
        other = ">REFERENCE_x type=reference note=mine\n"
        self.assertEqual(alignment.sieved_header(other, 1, 9), other)

    def test_a_haplotype_is_its_row_and_its_trusted_indels(self):
        self.assertEqual(
            alignment.parse_accession("SRR1 cov=0.9721 pid=99.87 status=CLEAN_FULL_LENGTH"),
            ("SRR1", "CLEAN_FULL_LENGTH", ()))
        self.assertEqual(
            alignment.parse_accession("SRR1 cov=1.0000 pid=99.67 status=CLEAN_FULL_LENGTH "
                                      "anchor=B.1.1.7 indels=31del,5_6insA(edge),90_91insGCA"),
            ("SRR1", "CLEAN_FULL_LENGTH", ("31del", "90_91insGCA")))
        self.assertEqual(
            alignment.parse_accession("a b|c/d cov=0.6 pid=99.00 status=CLEAN_PARTIAL "
                                      "indels=620del(edge)"),
            ("a b|c/d", "CLEAN_PARTIAL", ()))
        self.assertEqual(
            alignment.parse_haplotype("haplotype_00002 count=12 freq=0.25000 "
                                      "tag=variant_rank_2 indels=685_686insT,709del"),
            (12, ("685_686insT", "709del")))
        self.assertEqual(alignment.parse_haplotype("haplotype_100000 count=1 freq=0.00001 "
                                                   "tag=WT"), (1, ()))
        for not_one in ("SRR1 cov=1.0 pid=99 flag=FRAMESHIFT", "SRR1", "haplotype_00001 tag=WT"):
            self.assertIsNone(alignment.parse_accession(not_one))
            self.assertIsNone(alignment.parse_haplotype(not_one))

    def test_records_join_wrapped_lines_and_leave_case_alone(self):
        text = ">a b\r\nACgt\r\n--AC\r\n>c\n\n>d\nN\n"
        self.assertEqual(list(alignment.records(io.StringIO(text))),
                         [("a b", "ACgt--AC"), ("c", ""), ("d", "N")])
        with self.assertRaisesRegex(ValueError, "not a FASTA"):
            list(alignment.records(io.StringIO("accession\tx\n>a\nAC\n")))

    def test_a_frequency_that_ties_at_five_places_is_written_as_the_walker_writes_it(self):
        # Pinned on the walker's side by `a_frequency_that_ties_at_five_places_...` in msa.rs.
        out = io.StringIO()
        alignment.write_collapsed(out, "g", 3, "ACG", [(("ACG", ()), 58), (("ACC", ()), 3),
                                                       (("A-G", ("2del",)), 2),
                                                       (("ACT", ()), 1)], 64)
        self.assertEqual([ln for ln in out.getvalue().splitlines() if ln.startswith(">h")], [
            ">haplotype_00001 count=58 freq=0.90625 tag=WT",
            ">haplotype_00002 count=3 freq=0.04688 tag=variant_rank_2",
            ">haplotype_00003 count=2 freq=0.03125 tag=variant_rank_3 indels=2del",
            ">haplotype_00004 count=1 freq=0.01562 tag=variant_rank_4",
        ])


class TestIdentityWithTile(Work):
    def setUp(self):
        super().setUp()
        self.whole = self.tile("whole", COHORT, "--accession-table", "--per-accession",
                               "--include-partials")
        self.per = str(self.dir / "whole.accessions.fasta")

    def test_the_cohort_is_what_the_cases_below_need(self):
        headers = [h for h, _ in rows_of(self.whole)]
        self.assertEqual(headers, [
            f"REFERENCE_cds60 len=60 count={N_CLEAN} type=reference",
            "haplotype_00001 count=3 freq=0.27273 tag=variant_rank_1",
            "haplotype_00002 count=2 freq=0.18182 tag=variant_rank_2",
            "haplotype_00003 count=2 freq=0.18182 tag=WT",
            "haplotype_00004 count=2 freq=0.18182 tag=variant_rank_4",
            "haplotype_00005 count=1 freq=0.09091 tag=variant_rank_5 indels=30_31insGCA",
            "haplotype_00006 count=1 freq=0.09091 tag=variant_rank_6 indels=31_36del",
        ])
        per = dict(rows_of(self.per))
        self.assertIn("EDGE1 cov=1.0000 pid=99.00 status=CLEAN_FULL_LENGTH "
                      "indels=5_6insT(edge)", per)
        self.assertTrue(any(h.startswith("PART1 ") and "CLEAN_PARTIAL" in h for h in per))

    def test_the_rows_of_one_run_merge_to_its_own_alignment(self):
        out, log, _ = self.merge([self.per], "m", "--accession-table")
        self.assertEqual(Path(out).read_bytes(), Path(self.whole).read_bytes())
        self.assertIn("1 clean-partial row(s) passed over", log)
        s = self.summary("m")
        self.assertEqual(s["discards"], {"accessions": {"clean_partial": 1}})
        self.assertEqual((s["run"]["n_records"], s["run"]["n_ok"]), (N_CLEAN + 1, N_CLEAN))
        # One row read did not reach the alignment.
        self.assertEqual((s["run"]["status"], s["run"]["exit_code"]), ("partial", 0))
        self.assertEqual(s["inputs"]["source"]["n_requested"], N_CLEAN + 1)
        # Every clean accession, with the id the run itself gave it, and no other.
        want = {a: h for a, h in ids_of(self.dir / "whole.accessions.tsv").items() if h}
        self.assertEqual(ids_of(self.dir / "m.accessions.tsv"), want)
        self.assertEqual(len(want), N_CLEAN)

    def test_contiguous_shards_in_order_merge_to_the_whole_run(self):
        shards = [self.tile(f"s{i}", part, "--no-merge") for i, part in enumerate(SHARDS)]
        out, _, _ = self.merge(shards, "m", "--accession-table")
        self.assertEqual(Path(out).read_bytes(), Path(self.whole).read_bytes())
        want = {a: h for a, h in ids_of(self.dir / "whole.accessions.tsv").items() if h}
        self.assertEqual(ids_of(self.dir / "m.accessions.tsv"), want)
        lines = (self.dir / "m.accessions.tsv").read_text().splitlines()
        self.assertEqual(lines[0], "accession\tinput\thaplotype_id")
        self.assertEqual(lines[1], f"A1\t{shards[0]}\thaplotype_00001")
        self.assertEqual([ln.split("\t")[0] for ln in lines[1:]],
                         [a for a in COHORT if a not in ("PART1", "STOP1")])
        s = self.summary("m")
        self.assertEqual(s["inputs"]["alignments"],
                         {"n": 3, "per_accession": 3, "collapsed": 0, "with_summary": 3,
                          "nonzero_exit": 0, "both_forms": 0})
        self.assertEqual(s["cohort"], {
            "clean": N_CLEAN, "clean_unique_haplotypes": 6, "clean_with_indels": 2,
            "wildtype_count": 2, "wildtype_fraction": round(2 / N_CLEAN, 6),
            "shannon_entropy_bits": s["cohort"]["shannon_entropy_bits"]})
        tiled = json.loads((self.dir / "whole.summary.json").read_text())["cohort"]
        for key in ("clean_unique_haplotypes", "wildtype_count", "wildtype_fraction",
                    "shannon_entropy_bits"):
            self.assertEqual(s["cohort"][key], tiled[key], key)

    def test_any_other_order_or_kind_changes_only_the_order_of_ties(self):
        per = [self.tile(f"s{i}", part, "--no-merge") for i, part in enumerate(SHARDS)]
        col = [self.tile(f"c{i}", part) for i, part in enumerate(SHARDS)]
        want = counted(self.whole)
        self.assertEqual(sum(want.values()), N_CLEAN)
        for name, inputs in (("reversed", per[::-1]), ("collapsed", col),
                             ("mixed", [col[0], per[1], col[2]])):
            with self.subTest(name):
                out, _, _ = self.merge(inputs, name)
                self.assertEqual(counted(out), want)
                self.assertEqual([h.split(" ")[1] for h, _ in rows_of(out)[1:]],
                                 [h.split(" ")[1] for h, _ in rows_of(self.whole)[1:]])
        # Reversed, `C` is met before `B`: the same haplotypes, in another order.
        self.assertNotEqual(Path(self.dir / "reversed.fasta").read_bytes(),
                            Path(self.whole).read_bytes())

    def test_a_merge_can_be_merged_again(self):
        per = [self.tile(f"s{i}", part, "--no-merge") for i, part in enumerate(SHARDS)]
        first, _, _ = self.merge(per[:2], "first")
        out, _, _ = self.merge([first, per[2]], "second")
        self.assertEqual(counted(out), counted(self.whole))
        again, _, _ = self.merge([self.whole], "again")
        self.assertEqual(Path(again).read_bytes(), Path(self.whole).read_bytes())

    def test_random_cohorts_cut_at_random_merge_to_the_whole_run(self):
        rng = random.Random(20261209)
        pool = [k for k in KINDS if k not in ("PART", "STOP")] + ["PART", "STOP"]
        for trial in range(12):
            n = rng.randint(1, 40)
            cohort = [f"{rng.choice(pool)}{i}" for i in range(n)]
            cuts = sorted(rng.sample(range(1, n), min(rng.randint(0, 4), n - 1)))
            parts = [cohort[a:b] for a, b in zip([0, *cuts], [*cuts, n])]
            with self.subTest(trial=trial, cohort=cohort, cuts=cuts):
                whole = self.tile(f"w{trial}", cohort, "--allow-empty")
                shards = [self.tile(f"w{trial}p{i}", p, "--no-merge", "--allow-empty")
                          for i, p in enumerate(parts)]
                out, _, _ = main(["merge", "-i", *shards, "-o",
                                  str(self.dir / f"m{trial}.fasta"), "--allow-empty"])
                self.assertEqual(out, 0)
                self.assertEqual((self.dir / f"m{trial}.fasta").read_bytes(),
                                 Path(whole).read_bytes())


class TestWalkerAlignments(Work):
    """Rows the walker wrote. The files under tests/fixtures/merge are regenerated and
    compared by the walker's own tests, and the golden ones by bench/check_golden.sh."""

    def test_each_golden_accession_merges_to_its_golden_alignment(self):
        pairs = sorted(GOLDEN.glob("*.accessions.fasta"))
        self.assertEqual(len(pairs), 3)
        for per in pairs:
            want = per.with_name(per.name.replace(".accessions.fasta", ".msa.fasta"))
            with self.subTest(per.name):
                out, _, _ = self.merge([str(per)], "g")
                self.assertEqual(Path(out).read_bytes(), want.read_bytes())
                out, _, _ = self.merge([str(want)], "g2")
                self.assertEqual(Path(out).read_bytes(), want.read_bytes())

    def test_two_walked_shards_merge_to_the_cohort_walked_whole(self):
        shards = [str(WALKED / f"walk_shard_{i}.fasta") for i in (1, 2)]
        out, _, _ = self.merge(shards)
        self.assertEqual(Path(out).read_bytes(), (WALKED / "walk_whole.fasta").read_bytes())
        self.assertEqual(self.summary()["cohort"]["clean_with_indels"], 4)

    def test_a_walked_shard_merged_alone_is_the_walkers_own_collapse(self):
        for i in (1, 2):
            out, _, _ = self.merge([str(WALKED / f"walk_shard_{i}.fasta")], f"one{i}")
            self.assertEqual(Path(out).read_bytes(),
                             (WALKED / f"walk_shard_{i}.collapsed.fasta").read_bytes())

    def test_collapsed_shards_give_the_counts_and_not_always_the_order(self):
        whole = WALKED / "walk_whole.fasta"
        out, _, _ = self.merge([str(WALKED / f"walk_shard_{i}.collapsed.fasta") for i in (1, 2)])
        self.assertEqual(counted(out), counted(whole))
        # Over the cohort two haplotypes tie, and the one met first is first. The first
        # shard alone holds the other twice, so its collapsed form lists that one first.
        a, b = (row for _h, row in rows_of(whole)[2:4])
        self.assertEqual([row for _h, row in rows_of(out)[2:4]], [b, a])


class TestRefusals(Work):
    def setUp(self):
        super().setUp()
        self.per = self.tile("per", COHORT[:6], "--no-merge")
        self.col = self.tile("col", COHORT[9:])
        self.out = self.dir / "merged.fasta"
        self.out.write_text("KEEP\n")

    def refused(self, inputs, fragment, *flags, rc=1, summary=True):
        got, log, err = main(["merge", "-i", *inputs, "-o", str(self.out), *flags])
        self.assertEqual(got, rc, err)
        self.assertIn(fragment, err)
        self.assertEqual(log, "")
        self.assertEqual(self.out.read_text(), "KEEP\n", "an existing -o is not touched")
        left = [p.name for p in self.dir.iterdir() if p.suffix in (".part", ".ids")]
        self.assertEqual(left, [])
        path = self.dir / "merged.summary.json"
        self.assertEqual(path.is_file(), summary)
        if summary:
            run = json.loads(path.read_text())["run"]
            self.assertEqual((run["status"], run["exit_code"]), ("failed", rc))
            self.assertIn(fragment, run["error"])
            path.unlink()
        return err

    def edited(self, name, source, change):
        """A copy of `source` with `change(lines)` applied."""
        lines = Path(source).read_text().splitlines()
        change(lines)
        return self.write(name, "\n".join(lines) + "\n")

    def test_what_is_not_an_alignment_of_this_suite(self):
        flagged = self.tile("f", COHORT, "--flagged")
        a2m = self.tile("a", COHORT, "--a2m")
        cases = [
            (str(self.dir / "absent.fasta"), "No such file"),
            (self.write("empty.fasta", ""), "empty"),
            (self.write("table.tsv", table(COHORT[:2])), "not a FASTA"),
            (self.write("plain.fasta", f">SRR1\n{CDS60}\n"), "does not open with a reference row"),
            (str(self.dir / "f.flagged.fasta"), "(it looks like the rows --flagged writes)"),
            (str(self.dir / "a.a2m"), "(it looks like an A2M)"),
        ]
        self.assertTrue(Path(flagged).is_file() and Path(a2m).is_file())
        for path, fragment in cases:
            with self.subTest(fragment):
                self.refused([self.per, path], fragment)
        (self.dir / "binary.fasta").write_bytes(b">x\n\xff\xfe\xfd\n")
        self.refused([str(self.dir / "binary.fasta")], "not text")
        cut = gzip.compress(Path(self.per).read_bytes())[:-20]
        (self.dir / "cut.fasta").write_bytes(cut)
        self.refused([str(self.dir / "cut.fasta")], "truncated or corrupt gzip")

    def test_a_reference_row_that_does_not_hold_what_it_says(self):
        short = self.edited("short.fasta", self.per, lambda ls: ls.__setitem__(1, CDS60[:-3]))
        self.refused([short], "len=60 and holds 57 bases")
        twice = self.write("twice.fasta", Path(self.per).read_text() * 2)
        self.refused([twice], "second reference row")

    def test_alignments_on_different_references(self):
        other = CDS60[:20] + "T" + CDS60[21:]
        seq = self.edited("seq.fasta", self.per, lambda ls: ls.__setitem__(1, other))
        err = self.refused([self.per, seq], "rows on different references share no grid")
        self.assertIn(self.per, err)
        self.assertIn("seq.fasta", err)
        renamed = self.edited("id.fasta", self.per, lambda ls: ls.__setitem__(
            0, ">REFERENCE_other len=60 type=reference"))
        self.refused([self.per, renamed], "is on the reference other (60 nt")
        # Found before the first input is read through.
        self.refused([self.per, self.col, seq], "share no grid")

    def test_rows_that_are_not_what_their_file_holds(self):
        cases = [
            (lambda ls: ls.__setitem__(3, CDS60 + "A"), self.per, "61 long and the reference 60"),
            (lambda ls: ls.__setitem__(2, ">SRR1"), self.per, "is not a clean accession's row"),
            (lambda ls: ls.__setitem__(2, ">SRR1 cov=1.0 pid=9 status=FLAGGED_FRAMESHIFT"),
             self.per, "is not a clean accession's row"),
            (lambda ls: ls.__setitem__(2, ">haplotype_00001 count=2 freq=0.5 tag=WT"),
             self.per, "is not a clean accession's row"),
            (lambda ls: ls.__setitem__(2, ">A9 cov=1.0000 pid=99.00 status=CLEAN_FULL_LENGTH"),
             self.col, "is not a haplotype row with a count"),
            (lambda ls: ls.__setitem__(2, ls[2].replace("count=1", "count=0")),
             self.col, "is not a haplotype row with a count"),
        ]
        for i, (change, source, fragment) in enumerate(cases):
            with self.subTest(i):
                self.refused([self.edited(f"bad{i}.fasta", source, change)], fragment)

    def test_an_accession_counts_once(self):
        again = self.tile("again", ["B7", COHORT[2]], "--no-merge")
        err = self.refused([self.per, again], "WT1 is here and in")
        self.assertIn("an accession counts once", err)
        doubled = self.edited("doubled.fasta", self.per, lambda ls: ls.extend(ls[2:4]))
        self.refused([doubled], "A1 is here twice")

    def test_a_collapsed_alignment_is_merged_only_as_it_was_written(self):
        sieved = self.edited("sieved.fasta", self.col, lambda ls: ls.__delitem__(slice(-2, None)))
        self.refused([sieved], "it has been sieved or cut short")
        repeated = self.edited("repeated.fasta", self.col, lambda ls: ls.extend(ls[2:4]))
        self.refused([repeated], "repeats a haplotype of the same file")

    def test_what_a_sieve_thinned_is_refused_in_either_form(self):
        # The uncollapsed form has no count that would show the loss, so the sieve says it.
        def thinned(lines):
            del lines[-2:]
            n = (len(lines) - 2) // 2
            lines[0] = alignment.sieved_header(lines[0] + "\n", n, n + 1).rstrip("\n")

        for name, source in (("per", self.per), ("col", self.col)):
            sieved = self.edited(f"sieved_{name}.fasta", source, thinned)
            self.assertIn(" sieved=", Path(sieved).read_text().splitlines()[0])
            err = self.refused([sieved], "a sieve has thinned it (")
            self.assertIn("then sieve the result", err)
            # Before anything else is read through.
            self.refused([self.per if name == "col" else self.col, sieved],
                         "a sieve has thinned it (")

    def test_what_the_inputs_cannot_give_is_a_usage_error(self):
        err = self.refused([self.per, self.col], "--accession-table needs every input "
                           "uncollapsed", "--accession-table", rc=2)
        self.assertIn("col.fasta is collapsed", err)
        self.assertTrue(err.startswith("USAGE:\n    disassembler merge "))
        # On standard input its kind is known only once it is read.
        got, _, err = main(["merge", "-i", "-", "-o", str(self.out), "--accession-table"],
                           stdin=Path(self.col).read_bytes())
        self.assertEqual(got, 2, err)
        self.assertIn("standard input is collapsed", err)
        self.assertEqual(self.out.read_text(), "KEEP\n")
        self.assertFalse((self.dir / "merged.accessions.tsv.part").exists())
        (self.dir / "merged.summary.json").unlink()

        self.refused([self.per, self.per], "is given twice", rc=2, summary=False)
        self.refused(["-", "-"], "standard input, which can be read once", rc=2, summary=False)
        got, _, err = main(["merge", "-i", self.per, "-o", self.per])
        self.assertEqual(got, 2)
        self.assertIn("would overwrite the input", err)
        self.assertEqual(Path(self.per).read_bytes()[:10], b">REFERENCE")
        # The same file under another name: a symlink was read and then written over.
        before = Path(self.per).read_bytes()
        link = self.dir / "piece_1.fasta"
        link.symlink_to(self.per)
        for i, o in ((str(link), self.per), (self.per, str(link))):
            got, _, err = main(["merge", "-i", i, "-o", o])
            self.assertEqual(got, 2, err)
            self.assertIn("would overwrite the input", err)
            self.assertEqual(Path(self.per).read_bytes(), before)
        self.assertTrue(link.is_symlink())
        # An input at the name an output is staged under was emptied before it was read.
        part = self.dir / "all.fasta.part"
        part.write_bytes(before)
        got, _, err = main(["merge", "-i", str(part), "-o", str(self.dir / "all.fasta")])
        self.assertEqual(got, 2, err)
        self.assertIn("all.fasta.part, which is the input", err)
        self.assertEqual(part.read_bytes(), before)


class TestOutputs(Work):
    def setUp(self):
        super().setUp()
        self.per = [self.tile(f"s{i}", part, "--no-merge") for i, part in enumerate(SHARDS)]

    def test_only_the_alignment_and_its_summary_are_written_by_default(self):
        work = self.dir / "out"
        got, log, err = main(["merge", "-i", self.per[0], "-i", self.per[1], self.per[2],
                              "-o", str(work / "all.fasta")])
        self.assertEqual((got, err), (0, ""))
        self.assertEqual(sorted(p.name for p in work.iterdir()),
                         ["all.fasta", "all.summary.json"])
        self.assertIn("3 alignment(s) on cds60 (60 nt): 3 per-accession, 0 collapsed", log)
        self.assertIn(f"{N_CLEAN} accession(s) as 6 haplotype(s)", log)
        s = json.loads((work / "all.summary.json").read_text())
        self.assertEqual(list(s), ["schema", "tool", "inputs", "settings", "run", "discards",
                                   "cohort"])
        self.assertEqual((s["schema"], s["tool"]["name"], s["settings"]), (3, "merge", {}))
        self.assertEqual(s["inputs"]["references"][0]["id"], "cds60")
        # Accessions, as in every tool; the number of files is `alignments.n`.
        self.assertEqual(s["inputs"]["source"], {"kind": "file", "id": f"{self.per[0]} and 2 more",
                                                 "n_requested": N_CLEAN})
        self.assertEqual(s["inputs"]["alignments"]["n"], 3)
        self.assertEqual((s["run"]["status"], s["run"]["exit_code"]), ("ok", 0))

    def test_the_table_goes_where_it_is_told_and_a_stale_one_of_ours_is_removed(self):
        named = self.dir / "sub" / "elsewhere.tsv"
        self.merge(self.per, "m", "--accession-table", str(named))
        self.assertTrue(named.is_file())
        derived = self.dir / "m.accessions.tsv"
        self.assertFalse(derived.exists())
        self.merge(self.per, "m", "--accession-table")
        self.assertEqual(derived.read_text(), named.read_text())
        # A rerun that does not ask for it would leave a table describing another merge.
        self.merge(self.per[:2], "m")
        self.assertFalse(derived.exists())
        self.assertTrue(named.is_file(), "a named file is never a candidate")
        # A table of `tile` or `walk` at the same derived name is not ours to remove.
        derived.write_text("accession\tcoverage\tmean_pident\nA1\t1.0\t99.0\n")
        self.merge(self.per, "m")
        self.assertTrue(derived.is_file())

    def test_no_summary_writes_none_and_removes_an_earlier_one(self):
        out, _, _ = self.merge(self.per, "m")
        first = Path(out).read_bytes()
        self.assertTrue((self.dir / "m.summary.json").is_file())
        out, log, _ = self.merge(self.per, "m", "--no-summary")
        self.assertEqual(Path(out).read_bytes(), first)
        self.assertFalse((self.dir / "m.summary.json").exists())

    def test_nothing_clean_is_exit_1_unless_allowed(self):
        empty = [self.tile(f"e{i}", ["STOP1"], "--no-merge", "--allow-empty") for i in (1, 2)]
        out, _, err = self.merge(empty, "none", rc=1)
        self.assertIn("is empty; pass --allow-empty", err)
        self.assertEqual(Path(out).read_text(),
                         f">REFERENCE_cds60 len=60 count=0 type=reference\n{CDS60}\n")
        run = self.summary("none")["run"]
        self.assertEqual((run["status"], run["exit_code"], run["n_ok"]), ("failed", 1, 0))
        # --allow-empty changes the exit code and not the status, as in `walk` and `tile`.
        out, _, _ = self.merge(empty, "none", "--allow-empty")
        run = self.summary("none")["run"]
        self.assertEqual((run["status"], run["exit_code"], run["n_ok"]), ("failed", 0, 0))
        self.assertNotIn("error", run)
        # An empty shard beside a full one is nothing special.
        out, _, _ = self.merge([empty[0], *self.per], "some")
        self.assertEqual(Path(out).read_bytes(),
                         Path(self.tile("whole", COHORT)).read_bytes())

    def test_gzip_is_recognised_by_content_and_standard_input_is_read(self):
        whole = Path(self.tile("whole", COHORT)).read_bytes()
        packed = self.dir / "dataset_1.dat"
        packed.write_bytes(gzip.compress(Path(self.per[0]).read_bytes()))
        out, _, _ = self.merge([str(packed), *self.per[1:]], "gz")
        self.assertEqual(Path(out).read_bytes(), whole)
        for stdin in (Path(self.per[1]).read_bytes(),
                      gzip.compress(Path(self.per[1]).read_bytes())):
            got, _, err = main(["merge", "-i", self.per[0], "-", self.per[2], "-o",
                                str(self.dir / "piped.fasta"), "--accession-table"],
                               stdin=stdin)
            self.assertEqual(got, 0, err)
            self.assertEqual((self.dir / "piped.fasta").read_bytes(), whole)
            self.assertIn("C1\t-\thaplotype_00004",
                          (self.dir / "piped.accessions.tsv").read_text())
        s = self.summary("piped")
        self.assertEqual(s["inputs"]["source"]["kind"], "file")
        got, _, _ = main(["merge", "-i", "-", "-o", str(self.dir / "only.fasta")],
                         stdin=Path(self.per[0]).read_bytes())
        self.assertEqual(self.summary("only")["inputs"]["source"],
                         {"kind": "stdin", "id": "standard input", "n_requested": 4})

    def test_one_run_given_in_both_forms_is_warned_about(self):
        collapsed = self.tile("c0", SHARDS[0])
        _, _, err = self.merge([collapsed, self.per[0]], "twice")
        self.assertIn("If they are one run in two forms, it has been counted twice", err)
        self.assertIn(f"{collapsed} (collapsed) and {self.per[0]} (per-accession)", err)
        self.assertEqual(self.summary("twice")["inputs"]["alignments"]["both_forms"], 1)
        _, _, err = self.merge([collapsed, self.per[1]], "fine")
        self.assertEqual(err, "")
        self.assertEqual(self.summary("fine")["inputs"]["alignments"]["both_forms"], 0)

    def test_a_pipe_is_read_once(self):
        whole = Path(self.tile("whole", [a for s in SHARDS for a in s])).read_bytes()

        def feed(open_for_writing, data):
            def go():
                with open_for_writing() as f:
                    f.write(data)
            t = threading.Thread(target=go, daemon=True)
            t.start()
            return t

        # `/dev/fd/N`, which is what the shell gives for `<(zcat piece.gz)`.
        r, w = os.pipe()
        t = feed(lambda: os.fdopen(w, "wb"), gzip.compress(Path(self.per[1]).read_bytes()))
        try:
            out, _, err = self.merge([self.per[0], f"/dev/fd/{r}", self.per[2]], "fd")
        finally:
            os.close(r)
        t.join(10)
        self.assertEqual(Path(out).read_bytes(), whole)
        # A named pipe: opened twice, the second open waits for a writer that has gone.
        fifo = self.dir / "piece.fifo"
        os.mkfifo(fifo)
        t = feed(lambda: open(fifo, "wb"), Path(self.per[1]).read_bytes())
        out, _, err = self.merge([self.per[0], str(fifo), self.per[2]], "fifo")
        t.join(10)
        self.assertEqual(Path(out).read_bytes(), whole)
        self.assertEqual(self.summary("fifo")["inputs"]["alignments"]["with_summary"], 2)

    def test_a_piece_whose_run_did_not_exit_0_is_said_so(self):
        clean, _, err = self.merge(self.per, "clean")
        self.assertEqual(err, "")
        beside = Path(self.per[1]).with_suffix(".summary.json")
        own = json.loads(beside.read_text())

        def with_run(**changes):
            s = json.loads(json.dumps(own))
            s["run"].update(changes)
            return s

        def noted(s, name):
            beside.write_text(s if isinstance(s, str) else json.dumps(s))
            out, _, err = self.merge(self.per, name)
            self.assertEqual(Path(out).read_bytes(), Path(clean).read_bytes())
            a = self.summary(name)["inputs"]["alignments"]
            return (a["with_summary"], a["nonzero_exit"]), err

        # Some accessions of that piece errored, as a walk says it.
        s = with_run(exit_code=4)
        s["discards"]["accessions"]["error"] = 2
        got, err = noted(s, "short")
        self.assertEqual(got, (3, 1))
        self.assertIn(f"[warn] {self.per[1]} is from a run that exited 4 (2 accession(s) "
                      f"errored, by the summary beside it). What that run did not finish is "
                      f"not in the merged alignment.", err)
        self.assertEqual(self.summary("short")["run"]["exit_code"], 0)
        # A run that failed for a reason of its own.
        got, err = noted(with_run(exit_code=1, status="failed", error="disk full"), "failed")
        self.assertEqual(got, (3, 1))
        self.assertIn("exited 1 (disk full, by the summary beside it)", err)
        # A summary that is not this alignment's own says nothing about it.
        other_ref = json.loads(json.dumps(with_run(exit_code=4)))
        other_ref["inputs"]["references"][0]["sha256"] = "0" * 64
        other_tool = with_run(exit_code=4)
        other_tool["tool"]["name"] = "sieve"
        for s in (with_run(exit_code=4, n_ok=own["run"]["n_ok"] + 1), other_ref, other_tool,
                  "{not json", "[1, 2]"):
            got, err = noted(s, "other")
            self.assertEqual((got, err), ((2, 0), ""))
        # More than three are counted, not listed.
        for p in self.per:
            path = Path(p).with_suffix(".summary.json")
            s = json.loads(path.read_text()) if path != beside else json.loads(json.dumps(own))
            s["run"]["exit_code"] = 3
            path.write_text(json.dumps(s))
        extra = [self.tile(f"x{i}", [f"A{i + 7}"], "--no-merge") for i in range(2)]
        for p in extra:
            path = Path(p).with_suffix(".summary.json")
            s = json.loads(path.read_text())
            s["run"]["exit_code"] = 4
            path.write_text(json.dumps(s))
        _, _, err = self.merge(self.per + extra, "many")
        self.assertEqual(err.count("is from a run that exited"), 3)
        self.assertIn("and 2 more input(s) from runs that did not exit 0", err)
        self.assertEqual(self.summary("many")["inputs"]["alignments"]["nonzero_exit"], 5)

    def test_the_summary_does_not_grow_with_the_number_of_inputs(self):
        def many(n):
            paths = [self.tile(f"n{n}_{i}", [f"A{i}"], "--no-merge", "--no-summary")
                     for i in range(n)]
            self.merge(paths, f"many{n}")
            return (self.dir / f"many{n}.summary.json").read_text()
        few, lots = many(2), many(200)
        self.assertLess(abs(len(lots) - len(few)), 64)
        self.assertLess(len(lots), 4096)
        self.assertEqual(json.loads(lots)["cohort"]["clean"], 200)


if __name__ == "__main__":
    unittest.main()
