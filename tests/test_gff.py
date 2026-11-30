import unittest
from io import StringIO
from pathlib import Path

from hgvs_annotate.gff import load_gff, parse_gff
from hgvs_annotate.hgvs import annotate_protein_snv, annotate_snv


class GffTests(unittest.TestCase):
    def test_gene_linked_cds_without_exons(self):
        lines = StringIO(
            "chr1\ttest\tCDS\t101\t112\t.\t+\t0\tID=cds1;Parent=gene1\n"
            "chr1\ttest\tgene\t99\t115\t.\t+\t.\tID=gene1\n"
            "chr1\ttest\tgene\t201\t212\t.\t-\t.\tID=gene2\n"
            "chr1\ttest\tCDS\t201\t212\t.\t-\t0\tID=cds2;Parent=gene2\n"
            "chr1\ttest\tgene\t301\t310\t.\t+\t.\tID=noncoding\n"
        )
        transcripts = parse_gff(lines)
        self.assertEqual(set(transcripts), {"gene1", "gene2"})
        plus, minus = transcripts["gene1"], transcripts["gene2"]
        self.assertEqual(plus.exons, ((100, 112),))
        self.assertEqual(plus.seqid, "chr1")
        self.assertEqual((plus.cds_start, plus.cds_end), (100, 112))
        self.assertEqual(annotate_snv(103, "G", "A", plus), "gene1:c.4G>A")
        self.assertEqual(annotate_snv(208, "C", "T", minus), "gene2:c.4G>A")
        for transcript, pos, ref, alt in [(plus, 103, "G", "A"), (minus, 208, "C", "T")]:
            self.assertEqual(
                annotate_protein_snv(pos, ref, alt, transcript, "ATGGAATGGTAA"),
                "p.Glu2Lys",
            )

    def test_shared_features_and_out_of_order_records(self):
        lines = StringIO(
            "##gff-version 3\n"
            "\n"
            "chr1\ttest\tCDS\t201\t208\t.\t+\t2\tParent=tx%2C1,tx2;\n"
            "chr1\ttest\texon\t201\t210\t.\t+\t.\tParent=tx%2C1,tx2\n"
            "chr1\ttest\texon\t99\t104\t.\t+\t.\tParent=tx%2C1,tx2\n"
            "chr1\ttest\tCDS\t101\t104\t.\t+\t0\tParent=tx%2C1,tx2\n"
            "chr1\ttest\tmRNA\t99\t210\t.\t+\t.\tID=tx%2C1;transcript_id=NM_example.1\n"
            "chr1\ttest\tmRNA\t99\t210\t.\t+\t.\tID=tx2\n"
            "chr1\ttest\texon\t301\t310\t.\t+\t.\tParent=noncoding\n"
            "##FASTA\n>chr1\nACGT\n"
        )
        transcripts = parse_gff(lines)
        self.assertEqual(set(transcripts), {"tx,1", "tx2", "noncoding"})
        self.assertFalse(transcripts["noncoding"].is_coding)
        transcript = transcripts["tx,1"]
        self.assertEqual(transcript.seqid, "chr1")
        self.assertEqual(transcript.exons, ((98, 104), (200, 210)))
        self.assertEqual((transcript.cds_start, transcript.cds_end), (100, 208))
        self.assertEqual(annotate_snv(200, "A", "C", transcript), "NM_example.1:c.5A>C")
        self.assertEqual(annotate_protein_snv(200, "A", "C", transcript, "ATGGAATGGTAA"), "p.Glu2Ala")
        self.assertEqual(transcripts["tx2"].accession, "tx2")

    def test_negative_strand(self):
        lines = StringIO(
            "chr2\ttest\tmRNA\t791\t902\t.\t-\t.\tID=reverse\n"
            "chr2\ttest\texon\t791\t800\t.\t-\t.\tParent=reverse\n"
            "chr2\ttest\tCDS\t793\t800\t.\t-\t2\tParent=reverse\n"
            "chr2\ttest\texon\t897\t902\t.\t-\t.\tParent=reverse\n"
            "chr2\ttest\tCDS\t897\t900\t.\t-\t0\tParent=reverse\n"
        )
        transcript = parse_gff(lines)["reverse"]
        self.assertEqual(transcript.seqid, "chr2")
        self.assertEqual((transcript.cds_start, transcript.cds_end), (792, 900))
        self.assertEqual(annotate_snv(799, "T", "G", transcript), "reverse:c.5A>C")
        self.assertEqual(annotate_protein_snv(799, "T", "G", transcript, "ATGGAATGGTAA"), "p.Glu2Ala")

    def test_repository_gff(self):
        path = Path(__file__).resolve().parents[2] / "tests/integration/gff3/AT5G66790.gff3"
        transcripts = load_gff(path)
        self.assertEqual(set(transcripts), {"AT5G66790.1"})
        transcript = transcripts["AT5G66790.1"]
        self.assertEqual(transcript.exons, ((141, 895), (1137, 1182), (1278, 2531)))
        self.assertEqual((transcript.cds_start, transcript.cds_end), (180, 2387))
        self.assertEqual(transcript.position(180), "1")
        self.assertEqual(transcript.position(2387), "*1")


if __name__ == "__main__":
    unittest.main()
