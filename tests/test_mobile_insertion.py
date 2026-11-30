import unittest
from io import StringIO

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.hgvs import Transcript
from hgvs_annotate.variants import annotate_mobile_insertion


class MobileInsertionTests(unittest.TestCase):
    def test_rv2016_and_vcf_preservation(self):
        transcript = Transcript("gene-Rv2016", "+", ((2263425, 2264001),),
                                2263425, 2264001, "NC_000962.3")
        line = ("NC_000962.3\t2263621\t.\tA\t<INS:ME:IS6110>\t.\t.\t"
                "END=2263621;ANN=<INS:ME:IS6110>\tGT:AD\t1:0,59\n")
        output = StringIO()
        annotate_vcf([line], output, {"tx": transcript}, genome={}, upstream_distance=0)
        result = output.getvalue()
        self.assertIn("|c.196_197_ins[IS6110]|p.0?|", result)
        self.assertIn("ANN=<INS:ME:IS6110>|transcript_ablation|HIGH|gene-Rv2016|", result)
        self.assertIn("END=2263621;ANN=<INS:ME:IS6110>|", result)
        self.assertTrue(result.endswith("\tGT:AD\t1:0,59\n"))
        rerun = StringIO()
        annotate_vcf([result], rerun, {"tx": transcript}, upstream_distance=0)
        self.assertEqual(rerun.getvalue(), result)

    def test_strands(self):
        for strand, start in [("+", 294), ("-", 306)]:
            transcript = Transcript("tx", strand, ((100, 500),), 100, 500)
            self.assertEqual(annotate_mobile_insertion(start, "IS6110", transcript),
                             ("tx:c.194_195_ins[IS6110]", "p.0?", "transcript_ablation"))

    def test_regions_and_boundaries(self):
        for strand in ("+", "-"):
            transcript = Transcript("tx", strand, ((100, 120), (140, 160)), 105, 155)
            cases = [(110, "transcript_ablation"), (130, "intron_variant"),
                     (120, "transcript_variant"), (100, "transcript_variant"),
                     (160, "transcript_variant"), (105, "coding_sequence_variant"),
                     (155, "coding_sequence_variant"),
                     (102, "5_prime_UTR_variant" if strand == "+" else "3_prime_UTR_variant"),
                     (158, "3_prime_UTR_variant" if strand == "+" else "5_prime_UTR_variant"),
                     (90 if strand == "+" else 170, "upstream_gene_variant")]
            for start, consequence in cases:
                with self.subTest(strand=strand, start=start):
                    result = annotate_mobile_insertion(start, "IS6110", transcript)
                    self.assertEqual(result[2], consequence)
                    self.assertEqual(result[1], "p.0?" if consequence == "transcript_ablation" else None)
            noncoding = Transcript("rna", strand, transcript.exons)
            self.assertEqual(annotate_mobile_insertion(110, "IS6110", noncoding)[1:],
                             (None, "non_coding_transcript_exon_variant"))

    def test_mixed_alleles_and_upstream_selection(self):
        transcripts = {
            "tx": Transcript("tx", "+", ((100, 400),), 100, 400, "chr1"),
            "next": Transcript("next", "+", ((500, 600),), 500, 600, "chr1"),
        }
        line = "chr1\t294\t.\tA\t<INS:ME:IS6110>,G,<INS>,<INS:ME:>\t.\t.\t.\n"
        output = StringIO()
        annotate_vcf([line], output, transcripts, upstream_distance=300)
        result = output.getvalue()
        self.assertIn("<INS:ME:IS6110>|transcript_ablation|HIGH|tx|", result)
        self.assertIn("<INS:ME:IS6110>|upstream_gene_variant|MODIFIER|next|", result)
        self.assertIn("G|coding_sequence_variant|MODIFIER|tx|", result)
        self.assertNotIn("<INS>|", result)
        self.assertNotIn("<INS:ME:>|", result)


if __name__ == "__main__":
    unittest.main()
