import unittest

from hgvs_annotate.hgvs import Transcript, annotate_consequence_snv


class ConsequenceTests(unittest.TestCase):
    def test_coding_changes_on_both_strands(self):
        plus = Transcript("plus", "+", ((100, 104), (200, 208)), 100, 208)
        minus = Transcript("minus", "-", ((896, 900), (792, 800)), 792, 900)
        cases = [
            (200, "A", "C", "missense_variant"),  # Codon split across exons.
            (201, "A", "G", "synonymous_variant"),
            (203, "G", "A", "stop_gained"),
            (101, "T", "C", "start_lost"),
            (205, "T", "C", "stop_lost"),
            (207, "A", "G", "stop_retained_variant"),
        ]
        complement = str.maketrans("ACGT", "TGCA")
        for pos, ref, alt, expected in cases:
            with self.subTest(expected=expected):
                self.assertEqual(annotate_consequence_snv(pos, ref, alt, plus, "ATGGAATGGTAA"), expected)
                self.assertEqual(
                    annotate_consequence_snv(999 - pos, ref.translate(complement), alt.translate(complement), minus, "ATGGAATGGTAA"),
                    expected,
                )

    def test_regions_without_sequence(self):
        plus = Transcript("plus", "+", ((100, 110), (200, 210), (300, 310)), 202, 208)
        minus = Transcript("minus", "-", ((890, 900), (790, 800), (690, 700)), 792, 798)
        cases = {
            100: "5_prime_UTR_variant", 200: "5_prime_UTR_variant",
            203: "coding_sequence_variant", 209: "3_prime_UTR_variant",
            309: "3_prime_UTR_variant", 150: "intron_variant", 250: "intron_variant",
        }
        for pos, expected in cases.items():
            with self.subTest(pos=pos):
                self.assertEqual(annotate_consequence_snv(pos, "A", "C", plus), expected)
                self.assertEqual(annotate_consequence_snv(999 - pos, "T", "G", minus), expected)


if __name__ == "__main__":
    unittest.main()
