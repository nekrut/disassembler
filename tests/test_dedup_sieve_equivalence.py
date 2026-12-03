#!/usr/bin/env python3
"""The binary's `--dedup` against an independent dedup done here.

0.1.x removed exact duplicates in the wrapper before the binary ran. That moved into the
binary (kmer-diversity-sieve 0.3.0, `--dedup`), so this pins that the two agree: the same
records promoted, in the same order, whether the duplicates are removed beforehand or by the
flag.
"""
import random
import subprocess
import tempfile
import unittest
from pathlib import Path

from sievebin import sieve_or_skip

FIXTURE = Path(__file__).resolve().parent / "fixture_reconstructed.fasta"
FLAGS = ["--min-len", "0", "--max-n-frac", "1.0", "--threshold", "0.005", "--sketch", "256",
         "--no-month-partition", "--emit-by-record"]


def read_fasta(path):
    records, header, seq = [], None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq)))
            header, seq = line[1:], []
        else:
            seq.append(line.strip())
    if header is not None:
        records.append((header, "".join(seq)))
    return records


class TestDedupInTheBinary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bin = sieve_or_skip()

    def setUp(self):
        self.work = Path(tempfile.mkdtemp())

    def promote(self, records, name, *extra):
        src, out = self.work / f"{name}.in.fasta", self.work / f"{name}.out.fasta"
        src.write_text("".join(f">{h}\n{s}\n" for h, s in records))
        r = subprocess.run([self.bin, "--input", str(src), *FLAGS, *extra,
                            "--output", str(out)], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        return read_fasta(out), r.stdout

    def inflated(self):
        """The fixture with every record repeated, some in lower case, shuffled."""
        rng = random.Random(5)
        base = read_fasta(FIXTURE)
        copies = [(f"{h} copy{i}", s.lower() if i % 2 else s)
                  for h, s in base for i in range(rng.randint(1, 4))]
        records = base + copies
        rng.shuffle(records)
        return records

    def test_dedup_matches_removing_the_duplicates_first(self):
        records = self.inflated()
        seen, unique = set(), []
        for h, s in records:
            if s.upper() not in seen:
                seen.add(s.upper())
                unique.append((h, s))
        self.assertLess(len(unique), len(records))

        with_flag, report = self.promote(records, "flag", "--dedup")
        beforehand, _ = self.promote(unique, "pre")
        self.assertEqual(with_flag, [(h, s.upper()) for h, s in beforehand])
        self.assertIn(f"DUPLICATE (exact)  : {len(records) - len(unique)}", report)

    def test_the_first_copy_is_the_one_kept(self):
        a = read_fasta(FIXTURE)[0][1]
        got, _ = self.promote([("first", a), ("second", a), ("third", a.lower())], "first",
                              "--dedup")
        self.assertEqual([h for h, _ in got], ["first"])

    def test_without_the_flag_the_report_has_no_duplicate_line(self):
        _, report = self.promote(read_fasta(FIXTURE), "plain")
        self.assertNotIn("DUPLICATE", report)


if __name__ == "__main__":
    unittest.main()
