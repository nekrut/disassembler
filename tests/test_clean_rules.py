"""The clean rules against the fixtures both engines share (`tests/fixtures/`).

The walker's port of the frame rule and the stop rule (`walker/src/clean/`) reads the same two
files, so the two implementations cannot drift without one of these suites failing.
"""
import importlib.util
import unittest
from pathlib import Path

from disassembler.cmd import tiler

FIXTURES = Path(__file__).resolve().parent / "fixtures"


def load_generator():
    spec = importlib.util.spec_from_file_location("make_fixtures",
                                                  FIXTURES / "make_fixtures.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rows(name):
    lines = (FIXTURES / name).read_text().splitlines()
    header = [l for l in lines if l.startswith("#")][-1][1:].split("\t")
    return [dict(zip(header, l.split("\t"))) for l in lines if l and not l.startswith("#")]


def listed(cell):
    return [] if cell == "." else cell.split(",")


def parse_indels(cell):
    out = []
    for spec in listed(cell):
        kind, pos, length, bases, edge = spec.split(":")
        out.append(tiler.Indel(kind, int(pos), int(length), bases, edge == "1"))
    return out


class TestFixturesAreCurrent(unittest.TestCase):
    """Each file is exactly what `make_fixtures.py` writes from the tiler today."""

    def test_genetic_codes(self):
        self.assertEqual((FIXTURES / "genetic_codes.tsv").read_text(),
                         load_generator().genetic_codes_text())

    def test_clean_rules(self):
        self.assertEqual((FIXTURES / "clean_rules.tsv").read_text(),
                         load_generator().clean_rules_text())

    def test_the_walkers_tables(self):
        gen = load_generator()
        self.assertEqual(gen.RUST_TABLES.read_text(), gen.rust_tables_text())


class TestGeneticCodes(unittest.TestCase):
    def test_every_table_is_64_residues_and_matches_the_tiler(self):
        codes = rows("genetic_codes.tsv")
        self.assertGreaterEqual(len(codes), 25)
        codons = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
        for r in codes:
            self.assertEqual(len(r["residues"]), 64, r["id"])
            table = tiler.codon_table_for(int(r["id"]))
            self.assertEqual("".join(table[c] for c in codons), r["residues"], r["id"])

    def test_the_differences_the_cases_rely_on(self):
        res = {int(r["id"]): r["residues"] for r in rows("genetic_codes.tsv")}
        at = lambda code, codon: res[code][
            sum("TCAG".index(b) * n for b, n in zip(codon, (16, 4, 1)))]
        self.assertEqual(res[1], res[11])
        self.assertEqual((at(11, "TGA"), at(4, "TGA")), ("*", "W"))
        self.assertEqual((at(11, "TAA"), at(6, "TAA")), ("*", "Q"))
        self.assertEqual((at(11, "CTG"), at(12, "CTG")), ("L", "S"))
        self.assertEqual((at(11, "AGA"), at(2, "AGA")), ("R", "*"))


class TestCleanRules(unittest.TestCase):
    def test_every_case(self):
        cases = rows("clean_rules.tsv")
        self.assertGreaterEqual(len(cases), 40)
        for c in cases:
            with self.subTest(c["id"]):
                table = tiler.codon_table_for(int(c["genetic_code"]))
                ref, row, indels = c["reference"], c["row"], parse_indels(c["indels"])
                is_cds, has_term, ref_stops = tiler.reference_frame(
                    ref, table, c["non_coding"] == "1")
                self.assertEqual(int(is_cds), int(c["exp_ref_is_cds"]))
                self.assertEqual(int(has_term), int(c["exp_has_term_stop"]))
                self.assertEqual([e.notation() for e in indels], listed(c["exp_notation"]))
                if c["exp_verdict"] == "ERROR_REFERENCE_STOPS":
                    self.assertTrue(ref_stops)
                    continue
                self.assertEqual(ref_stops, [])
                self.assertEqual(len(row), len(ref))
                v = tiler.clean_verdict(row, indels, len(ref), table, is_cds, has_term,
                                        int(c["max_internal_stops"]),
                                        c["allow_frameshifts"] == "1")
                self.assertEqual([e.notation() for e in v.in_frame], listed(c["exp_in_frame"]))
                self.assertEqual([e.notation() for e in v.frameshifts],
                                 listed(c["exp_shifted"]))
                self.assertEqual([str(s) for s in v.stop_codons],
                                 listed(c["exp_stop_codons"]))
                self.assertEqual(v.status, c["exp_verdict"])

    def test_the_cases_cover_what_they_claim(self):
        verdicts = {c["exp_verdict"] for c in rows("clean_rules.tsv")}
        self.assertEqual(verdicts, {"CLEAN_FULL_LENGTH", "FLAGGED_FRAMESHIFT",
                                    "FLAGGED_PREMATURE_STOPS", "ERROR_REFERENCE_STOPS"})
        codes = {c["genetic_code"] for c in rows("clean_rules.tsv")}
        self.assertTrue({"1", "2", "4", "6", "11", "12"} <= codes)


if __name__ == "__main__":
    unittest.main()
