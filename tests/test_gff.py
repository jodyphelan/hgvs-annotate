import unittest
from io import StringIO
from pathlib import Path

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.gff import load_gff, parse_gff
from hgvs_annotate.hgvs import annotate_protein_snv, annotate_snv


class GffTests(unittest.TestCase):
    def test_pseudogene_gene_and_transcript_metadata(self):
        lines = [
            "Chromosome\tena\tpseudogene\t2356729\t2358033\t.\t-\t.\tID=gene:Rv2098c;Name=PE_PGRS36;biotype=pseudogene;gene_id=Rv2098c\n",
            "Chromosome\tena\tpseudogene\t2356729\t2358033\t.\t-\t.\tID=transcript:Rv2098c;Parent=gene:Rv2098c;Name=PE_PGRS36-1;biotype=pseudogene;transcript_id=Rv2098c\n",
            "Chromosome\tena\texon\t2356729\t2358033\t.\t-\t.\tParent=transcript:Rv2098c;Name=Rv2098c-1;rank=1\n",
        ]
        for records in (lines, list(reversed(lines))):
            models = parse_gff(records)
            self.assertEqual(list(models), ["transcript:Rv2098c"])
            tx = models["transcript:Rv2098c"]
            self.assertEqual((tx.gene_name, tx.gene_id, tx.feature_id, tx.biotype),
                             ("PE_PGRS36", "Rv2098c", "Rv2098c", "pseudogene"))
            self.assertFalse(tx.is_coding)
            output = StringIO()
            annotate_vcf(["Chromosome\t2357268\t.\tTGCC\tT\t.\t.\t.\n"], output, models)
            self.assertIn('ANN=T|non_coding_transcript_exon_variant||PE_PGRS36|Rv2098c||Rv2098c|||n.763_765delGGC||||||', output.getvalue())

    def test_rna_gene_metadata_in_ann(self):
        lines = [
            "Chromosome\tena\trRNA_gene\t1471846\t1473382\t.\t+\t.\tID=gene:EBG00000313325;Name=rrs;biotype=rRNA;gene_id=EBG00000313325;logic_name=ena_rna\n",
            "Chromosome\tena\trRNA\t1471846\t1473382\t.\t+\t.\tID=transcript:EBG00000313325;Parent=gene:EBG00000313325;Name=rrs;biotype=rRNA;transcript_id=EBG00000313325\n",
            "Chromosome\tena\texon\t1471846\t1473382\t.\t+\t.\tParent=transcript:EBG00000313325;Name=EBG00000313325;rank=1\n",
        ]
        for records in (lines, list(reversed(lines))):
            models = parse_gff(records)
            tx = models["transcript:EBG00000313325"]
            self.assertEqual(tx.gene_name, "rrs")
            self.assertEqual(tx.gene_id, "EBG00000313325")
            self.assertFalse(tx.is_coding)
            output = StringIO()
            annotate_vcf(["Chromosome\t1472362\t.\tC\tT\t.\t.\t.\n"], output, models)
            self.assertIn('ANN=T|non_coding_transcript_exon_variant||rrs|EBG00000313325||EBG00000313325|||n.517C>T||||||', output.getvalue())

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
