"""Coordinate examples covering both strands and intronic tie breaking."""

import unittest

from hgvs_annotate.hgvs import Transcript, annotate_protein_snv, annotate_snv


class HgvsTests(unittest.TestCase):
    def test_coordinates_on_both_strands(self):
        exons = ((100, 110), (201, 211), (300, 310))
        plus = Transcript("example.1", "+", exons, 105, 305)
        minus = Transcript(
            "example.2", "-", tuple((1000 - end, 1000 - start) for start, end in exons),
            695, 895,
        )
        cases = {
            100: "-5", 104: "-1", 105: "1", 109: "5",
            110: "5+1", 155: "5+46", 156: "6-45", 200: "6-1",
            201: "6", 210: "15", 211: "15+1", 299: "16-1",
            300: "16", 304: "20", 305: "*1", 309: "*5",
        }
        for pos, coordinate in cases.items():
            with self.subTest(pos=pos):
                self.assertEqual(annotate_snv(pos, "A", "C", plus), f"example.1:c.{coordinate}A>C")
                self.assertEqual(annotate_snv(999 - pos, "A", "C", minus), f"example.2:c.{coordinate}T>G")

    def test_introns_in_utrs(self):
        transcript = Transcript("example.1", "+", ((100, 110), (201, 211), (300, 310)), 203, 208)
        self.assertEqual(transcript.position(110), "-3+1")
        self.assertEqual(transcript.position(200), "-2-1")
        self.assertEqual(transcript.position(211), "*3+1")
        self.assertEqual(transcript.position(299), "*4-1")

    def test_reject_indels(self):
        transcript = Transcript("example.1", "+", ((100, 110),), 100, 109)
        with self.assertRaises(ValueError):
            annotate_snv(105, "A", "AC", transcript)

    def test_protein_on_both_strands(self):
        # The start codon lies in exon 1; remaining codons lie in exon 2.
        plus = Transcript("example.1", "+", ((100, 105), (200, 211)), 102, 209)
        minus = Transcript("example.2", "-", ((895, 900), (789, 800)), 791, 898)
        cds = "ATGGAATGGTAA"
        cases = [
            (200, "G", "A", "p.Glu2Lys"),
            (202, "A", "G", "p.Glu2Glu"),
            (204, "G", "A", "p.Trp3Ter"),
            (103, "T", "C", "p.Met1?"),
            (206, "T", "C", "p.Ter4GlnextTer?"),
            (208, "A", "G", "p.Ter4Ter"),
            (100, "A", "C", None),
            (209, "A", "C", None),
            (150, "A", "C", None),
        ]
        complement = str.maketrans("ACGT", "TGCA")
        for pos, ref, alt, expected in cases:
            with self.subTest(pos=pos):
                self.assertEqual(annotate_protein_snv(pos, ref, alt, plus, cds), expected)
                self.assertEqual(
                    annotate_protein_snv(
                        999 - pos, ref.translate(complement), alt.translate(complement), minus, cds,
                    ),
                    expected,
                )

    def test_protein_codon_across_exon_boundary(self):
        plus = Transcript("example.1", "+", ((100, 104), (200, 208)), 100, 208)
        minus = Transcript("example.2", "-", ((896, 900), (792, 800)), 792, 900)
        self.assertEqual(annotate_protein_snv(200, "A", "C", plus, "ATGGAATGGTAA"), "p.Glu2Ala")
        self.assertEqual(annotate_protein_snv(799, "T", "G", minus, "ATGGAATGGTAA"), "p.Glu2Ala")

    def test_protein_reference_mismatch(self):
        transcript = Transcript("example.1", "+", ((100, 112),), 100, 112)
        with self.assertRaisesRegex(ValueError, "Reference allele"):
            annotate_protein_snv(103, "C", "A", transcript, "ATGGAATGGTAA")

    def test_protein_rejects_indels(self):
        transcript = Transcript("example.1", "+", ((100, 112),), 100, 112)
        with self.assertRaises(ValueError):
            annotate_protein_snv(103, "G", "GA", transcript, "ATGGAATGGTAA")


if __name__ == "__main__":
    unittest.main()
