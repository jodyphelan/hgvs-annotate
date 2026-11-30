import unittest
from io import StringIO

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.hgvs import Transcript, annotate_consequence_snv, annotate_protein_snv
from hgvs_annotate.variants import Edit, annotate_variant, reverse_complement


class UpstreamTests(unittest.TestCase):
    def setUp(self):
        self.plus = Transcript("tx", "+", ((100, 110), (200, 210)), 202, 208, "chr1")
        self.minus = Transcript("tx", "-", ((790, 800), (890, 900)), 792, 798, "chr1")

    def test_upstream_coordinates_include_spliced_utr(self):
        # Twelve spliced UTR bases precede the CDS; genomic introns don't count.
        for transcript, pos, ref, alt in [(self.plus, 99, "A", "G"), (self.minus, 900, "T", "C")]:
            with self.subTest(strand=transcript.strand):
                self.assertEqual(annotate_variant(Edit(pos, ref, alt), transcript),
                                 ("tx:c.-13A>G", None, "upstream_gene_variant"))
                self.assertEqual(annotate_consequence_snv(pos, ref, alt, transcript), "upstream_gene_variant")
                self.assertIsNone(annotate_protein_snv(pos, ref, alt, transcript, "ATGTAA"))
        self.assertEqual(annotate_consequence_snv(100, "A", "G", self.plus), "5_prime_UTR_variant")
        self.assertEqual(annotate_consequence_snv(899, "T", "C", self.minus), "5_prime_UTR_variant")

    def test_upstream_indels_on_both_strands(self):
        cases = [
            (Edit(97, "AC", ""), "tx:c.-15_-14del"),
            (Edit(99, "", "AC"), "tx:c.-14_-13insAC"),
        ]
        for edit, dna in cases:
            with self.subTest(edit=edit):
                self.assertEqual(annotate_variant(edit, self.plus), (dna, None, "upstream_gene_variant"))
                mirrored = Edit(1000 - edit.end, reverse_complement(edit.ref), reverse_complement(edit.alt))
                self.assertEqual(annotate_variant(mirrored, self.minus), (dna, None, "upstream_gene_variant"))
        self.assertEqual(annotate_variant(Edit(99, "AA", ""), self.plus), (None, None, "transcript_variant"))
        self.assertEqual(annotate_variant(Edit(100, "", "A"), self.plus), (None, None, "transcript_variant"))

    def test_vcf_window_and_strand(self):
        for transcript, positions in [(self.plus, [94, 95, 99, 210]), (self.minus, [905, 904, 900, 789])]:
            lines = [f"chr1\t{pos + 1}\t.\tA\tG\t.\tPASS\t.\n" for pos in positions]
            with self.subTest(strand=transcript.strand):
                output = StringIO()
                annotate_vcf(lines, output, {"tx": transcript}, upstream_distance=5)
                records = output.getvalue().splitlines()
                self.assertNotIn("ANN=", records[0])
                self.assertIn("upstream_gene_variant", records[1])
                self.assertIn("upstream_gene_variant", records[2])
                self.assertNotIn("ANN=", records[3])  # Downstream is not upstream.
                disabled = StringIO()
                annotate_vcf(lines, disabled, {"tx": transcript}, upstream_distance=0)
                self.assertNotIn("ANN=", disabled.getvalue())

    def test_variant_can_be_coding_and_upstream_of_another_model(self):
        coding = Transcript("coding", "+", ((90, 110),), 90, 108, "chr1")
        output = StringIO()
        annotate_vcf(["chr1\t100\t.\tA\tG\t.\tPASS\t.\n"], output,
                     {"coding": coding, "tx": self.plus}, upstream_distance=5)
        self.assertIn("G|coding_sequence_variant|MODIFIER|coding|", output.getvalue())
        self.assertIn("G|upstream_gene_variant|MODIFIER|tx|", output.getvalue())


if __name__ == "__main__":
    unittest.main()
