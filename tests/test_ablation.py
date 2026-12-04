import unittest
from io import StringIO

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.hgvs import Transcript
from hgvs_annotate.variants import Edit, annotate_deletion, annotate_variant


class AblationTests(unittest.TestCase):
    def test_katg_example(self):
        transcript = Transcript("gene-Rv1908c", "-", ((2153888, 2156111),), 2153888, 2156111, "NC_000962.3")
        output = StringIO()
        line = (
            "NC_000962.3\t2153726\tDEL00000020\tT\t<DEL>\t3165\tPASS\t"
            "PRECISE;SVTYPE=DEL;END=2163016;CIPOS=-3,3;CIEND=-3,3\tGT\t1/1\n"
        )
        # An ablation does not need FASTA or CDS extraction, even if provided.
        annotate_vcf([line], output, {"katG": transcript}, genome={}, upstream_distance=0)
        result = output.getvalue()
        self.assertIn("|c.-6905_*162del|p.0?|", result)
        self.assertIn("ANN=<DEL>|transcript_ablation||gene-Rv1908c|", result)
        self.assertIn("PRECISE;SVTYPE=DEL;END=2163016;CIPOS=-3,3;CIEND=-3,3", result)
        self.assertTrue(result.endswith("\tGT\t1/1\n"))

    def test_full_and_partial_deletions(self):
        for strand in ("+", "-"):
            transcript = Transcript("tx", strand, ((100, 110), (200, 210)), 103, 207)
            with self.subTest(strand=strand):
                self.assertEqual(annotate_deletion(98, 212, transcript),
                                 ("tx:c.-5_*5del", "p.0?", "transcript_ablation"))
                self.assertEqual(annotate_deletion(100, 210, transcript)[2], "transcript_ablation")
                self.assertEqual(annotate_deletion(101, 210, transcript)[2], "transcript_variant")
                self.assertEqual(annotate_deletion(100, 209, transcript)[2], "transcript_variant")
                # Removing only the CDS is not full transcript ablation.
                self.assertEqual(annotate_deletion(103, 207, transcript)[2], "transcript_variant")
                self.assertEqual(annotate_variant(Edit(98, "A" * 114, ""), transcript),
                                 ("tx:c.-5_*5del" + ("A" if strand == "+" else "T") * 114,
                                  "p.0?", "transcript_ablation"))

    def test_noncoding_ablation(self):
        transcript = Transcript("rna", "+", ((100, 110),))
        self.assertEqual(annotate_deletion(100, 110, transcript),
                         ("rna:n.1_10del", None, "transcript_ablation"))
        self.assertEqual(annotate_deletion(99, 111, transcript),
                         (None, None, "transcript_ablation"))

    def test_retained_anchor_does_not_count_as_deleted(self):
        transcript = Transcript("tx", "+", ((100, 110),), 100, 110, "chr1")
        for position, expected in [(100, "transcript_ablation"), (101, "transcript_variant")]:
            with self.subTest(position=position):
                output = StringIO()
                annotate_vcf([f"chr1\t{position}\t.\tA\t<DEL>\t.\tPASS\tEND=110\n"],
                             output, {"tx": transcript}, upstream_distance=0)
                self.assertIn(f"ANN=<DEL>|{expected}|", output.getvalue())

    def test_missing_end_is_reported(self):
        with self.assertRaisesRegex(ValueError, "END greater than POS"):
            annotate_vcf(["chr1\t100\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL\n"], StringIO(), {})


if __name__ == "__main__":
    unittest.main()
