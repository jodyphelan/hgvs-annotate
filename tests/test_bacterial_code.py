import unittest
from io import StringIO

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.hgvs import Transcript, annotate_consequence_snv, annotate_protein_snv
from hgvs_annotate.variants import Edit, _translate, annotate_variant, reverse_complement


class BacterialCodeTests(unittest.TestCase):
    def test_all_table11_starts_and_internal_assignments(self):
        for codon, internal in [("TTG", "Leu"), ("CTG", "Leu"), ("ATT", "Ile"),
                                ("ATC", "Ile"), ("ATA", "Ile"), ("ATG", "Met"),
                                ("GTG", "Val")]:
            with self.subTest(codon=codon):
                self.assertEqual(_translate(codon + codon + "TAA"), ["Met", internal, "*"])

    def test_start_changes_on_both_strands(self):
        cases = [("ATG", 0, "G", "p.Met1=", "initiator_codon_variant"),
                 ("GTG", 0, "T", "p.Met1=", "initiator_codon_variant"),
                 ("TTG", 2, "A", "p.Met1?", "start_lost"),
                 ("CTG", 1, "A", "p.Met1?", "start_lost"),
                 ("ATT", 2, "C", "p.Met1=", "initiator_codon_variant"),
                 ("ATC", 1, "C", "p.Met1?", "start_lost"),
                 ("ATA", 1, "C", "p.Met1?", "start_lost")]
        for strand in ("+", "-"):
            tx = Transcript("tx", strand, ((100, 109),), 100, 109)
            for codon, offset, alt, protein, consequence in cases:
                with self.subTest(strand=strand, codon=codon, alt=alt):
                    pos, ref = 100 + offset, codon[offset]
                    if strand == "-":
                        pos, ref, alt = 108 - offset, reverse_complement(ref), reverse_complement(alt)
                    cds = codon + "GAATAA"
                    self.assertEqual(annotate_protein_snv(pos, ref, alt, tx, cds), protein)
                    self.assertEqual(annotate_consequence_snv(pos, ref, alt, tx, cds), consequence)

    def test_internal_gtg_and_start_replacements(self):
        tx = Transcript("tx", "+", ((0, 12),), 0, 12)
        self.assertEqual(annotate_variant(Edit(3, "G", "A"), tx, "GTGGTGGAATAA")[1:],
                         ("p.Val2Met", "missense_variant"))
        self.assertEqual(annotate_variant(Edit(0, "GTG", "ATT"), tx, "GTGGTGGAATAA")[1:],
                         ("p.=", "synonymous_variant"))
        self.assertEqual(annotate_variant(Edit(0, "GTG", "GCC"), tx, "GTGGTGGAATAA")[1:],
                         ("p.Met1?", "start_lost"))
        self.assertEqual(annotate_variant(Edit(3, "GTG", ""), tx, "GTGGTGGAATAA")[1:],
                         ("p.Val2del", "conservative_inframe_deletion"))

    def test_vcf_default_with_fasta_and_without(self):
        tx = Transcript("tx", "+", ((0, 9),), 0, 9, "chr1")
        line = "chr1\t1\t.\tG\tA\t.\t.\t.\n"
        output = StringIO()
        annotate_vcf([line], output, {"tx": tx}, {"chr1": "GTGGAATAA"})
        self.assertIn("|p.Met1=|", output.getvalue())
        self.assertNotIn("p.Met1%3D", output.getvalue())
        self.assertIn("initiator_codon_variant||", output.getvalue())
        output = StringIO()
        annotate_vcf([line], output, {"tx": tx})
        self.assertIn("coding_sequence_variant", output.getvalue())


if __name__ == "__main__":
    unittest.main()
