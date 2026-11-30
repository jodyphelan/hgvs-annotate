import unittest
from io import StringIO

from hgvs_annotate.cli import annotate_vcf, coding_sequence
from hgvs_annotate.hgvs import Transcript


class AnnotationTests(unittest.TestCase):
    def test_vcf_alleles_and_preserved_columns(self):
        transcript = Transcript("tx", "+", ((0, 12),), 0, 12, "chr1")
        vcf = (
            '##fileformat=VCFv4.2\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
            'chr1\t4\t.\tG\tA,C,GA\t60\tPASS\tDP=10\tGT\t1/2\n'
            'other\t4\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n'
        )
        output = StringIO()
        annotate_vcf(StringIO(vcf), output, {"tx": transcript}, {"chr1": "ATGGAATGGTAA"})
        result = output.getvalue()
        self.assertIn("DP=10;ANN=", result)
        self.assertIn("|c.4G>A|p.Glu2Lys|4/12|4/12|2/3||", result)
        self.assertIn("|c.4G>C|p.Glu2Gln|", result)
        self.assertIn("\tGT\t1/2\n", result)
        self.assertIn("A|missense_variant|MODERATE|tx|tx|transcript|tx|", result)
        self.assertIn("C|missense_variant|MODERATE|tx|tx|transcript|tx|", result)
        self.assertEqual(result.count("##INFO=<ID=ANN,"), 1)
        self.assertTrue(result.endswith('other\t4\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n'))
        repeated = StringIO()
        annotate_vcf(StringIO(result), repeated, {"tx": transcript}, {"chr1": "ATGGAATGGTAA"})
        self.assertEqual(result, repeated.getvalue())

    def test_dna_only_overlapping_models(self):
        plus = Transcript("plus", "+", ((0, 12),), 0, 12, "chr1")
        minus = Transcript("minus", "-", ((0, 12),), 0, 12, "chr1")
        output = StringIO()
        annotate_vcf(["chr1\t4\t.\tG\tA\t.\tPASS\t.\n"], output, {"p": plus, "m": minus})
        self.assertIn("|c.4G>A||4/12|4/12|2/3||", output.getvalue())
        self.assertIn("|c.9C>T||9/12|9/12|3/3||", output.getvalue())
        self.assertIn("A|coding_sequence_variant|MODIFIER|plus|", output.getvalue())
        self.assertIn("A|coding_sequence_variant|MODIFIER|minus|", output.getvalue())

    def test_spliced_cds_on_both_strands(self):
        plus = Transcript("plus", "+", ((0, 6), (10, 20)), 2, 18, "chr1")
        minus = Transcript("minus", "-", ((0, 6), (10, 20)), 2, 18, "chr1")
        genome = {"chr1": "CCATGGNNNNAATGGTAACC"}
        self.assertEqual(coding_sequence(plus, genome), "ATGGAATGGTAA")
        self.assertEqual(coding_sequence(minus, genome), "TTACCATTCCAT")


if __name__ == "__main__":
    unittest.main()
