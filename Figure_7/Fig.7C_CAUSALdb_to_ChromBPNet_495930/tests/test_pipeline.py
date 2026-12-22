"""Small offline regression tests. No genome, database or live API is required."""
import hashlib
import json
import os
from pathlib import Path
import tempfile
import unittest

from alleles import normalize, scorer_edit, strict_edit, matching_pairs
from assemble import from_study, identifier, read_evidence
from records import Row
from selection import select, join_lift, SOURCE, MAPPED, emit


class Sequence:
    def __init__(self, bases):
        self.bases = bases
        self.length = {"chr1": len(bases)}

    def seq(self, chrom, start, stop):
        return self.bases[start:stop]


class Tests(unittest.TestCase):
    def setUp(self):
        stage = tempfile.TemporaryDirectory()
        self.addCleanup(stage.cleanup)
        self.tmp = Path(stage.name)
        self.tmp.chmod(0o755)
        self.row = Row(8, 8, "chr1", 100, "+", "chr1", 100, "rs8", "T", "TT")
        self.genome = Sequence("C" * 1100 + "TA" + "C" * 1100)

    def test_threshold_missing_and_ordered_deduplication(self):
        raw = self.tmp / "test.txt"
        with raw.open("w") as fh:
            emit(fh, "chr", "bp", "rsid", "ea", "nea", "susie", "study")
            for value in ("-1.0", "", "NA", "0.05", "0.050001", "0.4"):
                emit(fh, 1, 20, "rs2", "A", "T", value, "A")
            emit(fh, 1, 20, "rs2", "T", "A", "0.9", "B")
            emit(fh, 1, 3, "rs1", "G", "A", "0.8", "C")
        qc = select(raw, self.tmp)
        self.assertEqual((qc["pip_rows"], qc["hg19_unique"]), (4, 3))
        self.assertTrue((self.tmp / SOURCE).read_text().splitlines()[1].startswith("1\t3\t"))

    def test_reverse_strand_and_unmapped(self):
        (self.tmp / SOURCE).write_text("chr\tbp\trsid\tea\tnea\n1\t1\trs1\tA\tC\n"
                                       "1\t2\trs2\tT\tTA\n1\t3\trs3\tT\tC\n")
        lift = self.tmp / "lift"
        lift.write_text("chr1\t6\t7\t1\t0\t-\nchr1\t7\t8\t2\t0\t-\n")
        lost = self.tmp / "lost"
        lost.write_text("#test\nchr1\t2\t3\t3\t0\t+\n")
        qc = join_lift(self.tmp, lift, lost)
        self.assertEqual((qc["mapped"], qc["reverse_indels"], qc["unmapped"]), (1, 1, 1))
        self.assertIn("1\t7\trs1\tT\tG\n", (self.tmp / MAPPED).read_text())

    def test_unordered_group_preserves_locus(self):
        self.assertEqual(self.row.key(), self.row._replace(ea="TT", nea="T").key())
        self.assertNotEqual(self.row.key(), self.row._replace(hp=101).key())
        self.assertNotEqual(self.row.key(), self.row._replace(rsid="rs9").key())

    def test_repeated_bases_left_align(self):
        g = Sequence("CTTTG")
        self.assertEqual(normalize(g, "chr1", 2, "T", "TT"), (0, "C", "CT"))
        self.assertEqual(scorer_edit(0, "C", "CT"), (2, "-", "T"))
        self.assertIsNone(normalize(g, "chr1", 0, "G", "GT"))

    def test_padding_keeps_the_model_coordinate(self):
        self.assertEqual(strict_edit(self.genome, ("chr1", 1101, "-", "TA")),
                         (("chr1", 1101, "T", "TAT"), None))
        self.assertEqual(strict_edit(self.genome, ("chr1", 1101, "TA", "-")),
                         (("chr1", 1101, "TAC", "C"), None))

    def test_alternate_pair_and_ambiguous_window(self):
        self.assertEqual(strict_edit(self.genome, ("chr1", 1101, "A", "G"))[1], "ALT_ALT")
        g = Sequence("C" * 44 + "N" + self.genome.bases[45:])
        self.assertEqual(strict_edit(g, ("chr1", 1101, "T", "G"))[1], "nonACGT_in_2114bp")

    def test_confirmed_directions_only(self):
        g = Sequence("T" * 300)
        pairs = matching_pairs(self.row, g, g, {0, 1}, {0, 1})
        self.assertEqual(from_study(self.row, pairs, set()), [])
        self.assertEqual(from_study(self.row, pairs, {("19", "ins"), ("38", "del")}), [0, 1])
        with self.assertRaises(ValueError):
            from_study(self.row, {(0, 0)}, {("19", "del")})

    def test_previously_published_identifier(self):
        prior = (8, "review", "01", "01")
        pins = {"rank_ID_8": "deletion"}
        for ref, alt, expected in (("T", "-", "rank_ID_8"), ("-", "T", "rank_ID_8__insertion")):
            self.assertEqual(identifier(self.row, prior, "study_specific", (101, ref, alt),
                                        True, pins), expected)

    def test_reject_stale_evidence(self):
        (self.tmp / "manifest.json").write_text(json.dumps({"map_sha256": hashlib.sha256(b"a").hexdigest()}))
        wrong = self.tmp / "mapped.tsv"
        wrong.write_bytes(b"b")
        with self.assertRaisesRegex(ValueError, "Map mismatch"):
            read_evidence(self.tmp, wrong)


if __name__ == "__main__":
    os.umask(0o022)
    unittest.main()
