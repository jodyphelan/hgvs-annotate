import unittest
from io import StringIO

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.hgvs import Transcript
from hgvs_annotate.variants import Edit, annotate_variant, reverse_complement, trim_variant


class IndelTests(unittest.TestCase):
    def test_vcf_padding(self):
        self.assertEqual(trim_variant(2, "GGAA", "G"), Edit(3, "GAA", ""))
        self.assertEqual(trim_variant(5, "A", "ACCC"), Edit(6, "", "CCC"))
        self.assertEqual(trim_variant(2, "GGAAT", "GT"), Edit(3, "GAA", ""))

    def test_coding_indels_on_both_strands(self):
        cds = "ATGGAATGGCCTTAA"
        plus = Transcript("tx", "+", ((0, 15),), 0, 15)
        minus = Transcript("tx", "-", ((0, 15),), 0, 15)
        cases = [
            (Edit(3, "GAA", ""), "tx:c.4_6del", "p.Glu2del", "inframe_deletion"),
            (Edit(6, "", "CCC"), "tx:c.6_7insCCC", "p.Glu2_Trp3insPro", "inframe_insertion"),
            (Edit(3, "G", ""), "tx:c.4del", "p.Glu2fs", "frameshift_variant"),
            (Edit(3, "", "A"), "tx:c.3_4insA", "p.Glu2fs", "frameshift_variant"),
            (Edit(0, "ATG", ""), "tx:c.1_3del", "p.Met1?", "start_lost"),
        ]
        for edit, dna, protein, consequence in cases:
            with self.subTest(edit=edit):
                expected = (dna, protein, consequence)
                self.assertEqual(annotate_variant(edit, plus, cds, cds), expected)
                mirrored = Edit(15 - edit.end, reverse_complement(edit.ref), reverse_complement(edit.alt))
                self.assertEqual(annotate_variant(mirrored, minus, cds, reverse_complement(cds)), expected)

    def test_frameshift_short_form_and_immediate_stop(self):
        cds = "ATGGAACCTAAATAA"
        transcript = Transcript("tx", "+", ((0, len(cds)),), 0, len(cds))
        self.assertEqual(annotate_variant(Edit(3, "", "C"), transcript, cds)[1], "p.Glu2fs")
        self.assertEqual(annotate_variant(Edit(3, "", "T"), transcript, cds)[1], "p.Glu2Ter")

    def test_repeat_shifting_and_duplication(self):
        cds = "ATGAAAAAACCCTAA"
        plus = Transcript("tx", "+", ((0, 15),), 0, 15)
        minus = Transcript("tx", "-", ((0, 15),), 0, 15)
        for edit, expected in [(Edit(3, "A", ""), "tx:c.9del"), (Edit(3, "", "A"), "tx:c.9dupA")]:
            with self.subTest(edit=edit):
                self.assertEqual(annotate_variant(edit, plus, reference=cds)[0], expected)
                mirrored = Edit(15 - edit.end, reverse_complement(edit.ref), reverse_complement(edit.alt))
                self.assertEqual(annotate_variant(mirrored, minus, reference=reverse_complement(cds))[0], expected)

    def test_inframe_protein_duplication(self):
        cds = "ATGGAATGGCCTTAA"
        transcript = Transcript("tx", "+", ((0, 15),), 0, 15)
        result = annotate_variant(Edit(6, "", "GAA"), transcript, cds, cds)
        self.assertEqual(result, ("tx:c.4_6dupGAA", "p.Glu2dup", "inframe_insertion"))

    def test_duplication_sequence_in_transcript_orientation(self):
        cds = "ATGGGACCTTAA"
        for strand, position, inserted, reference in [
            ("+", 5, "GG", cds),
            ("-", 7, "CC", reverse_complement(cds)),
        ]:
            with self.subTest(strand=strand):
                tx = Transcript("tx", strand, ((0, 12),), 0, 12, "chr1")
                result = annotate_variant(Edit(position, "", inserted), tx, cds, reference)
                self.assertEqual(result[0], "tx:c.4_5dupGG")
                output = StringIO()
                anchor = reference[position - 1]
                annotate_vcf([f"chr1\t{position}\t.\t{anchor}\t{anchor + inserted}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": reference})
                self.assertIn("|c.4_5dupGG|", output.getvalue())

    def test_replacement_and_reference_check(self):
        cds = "ATGGAATGGCCTTAA"
        transcript = Transcript("tx", "+", ((0, 15),), 0, 15)
        result = annotate_variant(Edit(3, "GAA", "CCCTTT"), transcript, cds, cds)
        self.assertEqual(result, ("tx:c.4_6delinsCCCTTT", "p.Glu2delinsProPhe", "inframe_insertion"))
        with self.assertRaisesRegex(ValueError, "Reference allele"):
            annotate_variant(Edit(3, "CCC", ""), transcript, cds, cds)

    def test_regions_and_boundary_events(self):
        transcript = Transcript("tx", "+", ((0, 10), (20, 30)), 3, 27)
        self.assertEqual(annotate_variant(Edit(1, "A", ""), transcript)[2], "5_prime_UTR_variant")
        self.assertEqual(annotate_variant(Edit(28, "A", ""), transcript)[2], "3_prime_UTR_variant")
        self.assertEqual(annotate_variant(Edit(15, "AA", ""), transcript)[1:], (None, "intron_variant"))
        self.assertEqual(annotate_variant(Edit(9, "A" * 12, ""), transcript)[1:], (None, "transcript_variant"))
        self.assertEqual(annotate_variant(Edit(29, "AA", ""), transcript), (None, None, "transcript_variant"))
        self.assertEqual(annotate_variant(Edit(10, "", "A"), transcript)[1:], (None, "transcript_variant"))

    def test_vcf_indels_and_overlap_after_anchor(self):
        transcript = Transcript("tx", "+", ((3, 15),), 3, 15, "chr1")
        output = StringIO()
        annotate_vcf([
            "chr1\t3\t.\tCATG\tC\t.\tPASS\t.\n",
            "chr1\t6\t.\tG\tGCCC,<DUP>\t.\tPASS\t.\n",
        ], output, {"tx": transcript})
        result = output.getvalue()
        self.assertIn("|c.1_3del||", result)
        self.assertIn("|c.3_4insCCC||", result)
        self.assertIn("ANN=GCCC|inframe_insertion|MODERATE|tx|", result)
        self.assertNotIn("<DUP>|", result)


if __name__ == "__main__":
    unittest.main()
