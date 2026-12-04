import unittest
from io import StringIO
from unittest.mock import patch

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.gff import parse_gff
from hgvs_annotate.hgvs import Transcript, annotate_consequence_snv, annotate_protein_snv
from hgvs_annotate.variants import Edit, annotate_variant, reverse_complement


class NoncodingTests(unittest.TestCase):
    def test_rna_loader(self):
        for kind in ("tRNA", "rRNA", "ncRNA", "lnc_RNA", "transcript"):
            with self.subTest(kind=kind):
                transcripts = parse_gff(StringIO(
                    "chr1\ttest\texon\t101\t110\t.\t-\t.\tParent=rna1\n"
                    f"chr1\ttest\t{kind}\t101\t110\t.\t-\t.\tID=rna1;transcript_id=NR_example.1\n"
                ))
                transcript = transcripts["rna1"]
                self.assertFalse(transcript.is_coding)
                self.assertIsNone(transcript.cds_start)
                self.assertIsNone(transcript.cds_end)
                self.assertEqual(transcript.accession, "NR_example.1")
                self.assertEqual(transcript.seqid, "chr1")

    def test_substitutions_and_indels_on_both_strands(self):
        plus = Transcript("rna", "+", ((100, 110), (200, 210)))
        minus = Transcript("rna", "-", ((790, 800), (890, 900)))
        cases = [
            (Edit(200, "A", "G"), "rna:n.11A>G"),
            (Edit(202, "AC", ""), "rna:n.13_14delAC"),
            (Edit(202, "", "AC"), "rna:n.12_13insAC"),
        ]
        for edit, dna in cases:
            with self.subTest(edit=edit):
                expected = (dna, None, "non_coding_transcript_exon_variant")
                self.assertEqual(annotate_variant(edit, plus), expected)
                mirrored = Edit(1000 - edit.end, reverse_complement(edit.ref), reverse_complement(edit.alt))
                self.assertEqual(annotate_variant(mirrored, minus), expected)
        self.assertIsNone(annotate_protein_snv(200, "A", "G", plus, ""))

    def test_introns_upstream_and_exon_boundaries(self):
        transcript = Transcript("rna", "+", ((100, 110), (200, 210)))
        self.assertEqual(annotate_variant(Edit(110, "A", "G"), transcript),
                         ("rna:n.10+1A>G", None, "intron_variant"))
        self.assertEqual(annotate_variant(Edit(99, "A", "G"), transcript),
                         ("rna:n.-1A>G", None, "upstream_gene_variant"))
        self.assertEqual(annotate_variant(Edit(98, "", "A"), transcript),
                         ("rna:n.-3_-2insA", None, "upstream_gene_variant"))
        self.assertEqual(annotate_consequence_snv(99, "A", "G", transcript), "upstream_gene_variant")
        self.assertEqual(annotate_variant(Edit(109, "AA", ""), transcript)[2], "transcript_variant")

    def test_vcf_with_fasta_never_translates_noncoding_models(self):
        transcript = Transcript("rna", "+", ((0, 4),), seqid="chr1")
        output = StringIO()
        with patch("hgvs_annotate.cli.coding_sequence", side_effect=AssertionError("No CDS should be extracted")):
            annotate_vcf([
                "chr1\t2\t.\tC\tT,CA\t.\tPASS\t.\n",
            ], output, {"rna": transcript}, {"chr1": "ACGT"})
        self.assertIn("|n.2C>T||||||", output.getvalue())
        self.assertIn("|n.2_3insA||", output.getvalue())
        self.assertIn("T|non_coding_transcript_exon_variant||rna|", output.getvalue())
        self.assertIn("CA|non_coding_transcript_exon_variant||rna|", output.getvalue())


if __name__ == "__main__":
    unittest.main()
