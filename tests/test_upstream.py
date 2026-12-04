import unittest
from io import StringIO

from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.hgvs import Transcript, annotate_consequence_snv, annotate_protein_snv
from hgvs_annotate.variants import Edit, annotate_variant, reverse_complement


class UpstreamTests(unittest.TestCase):
    def test_upstream_rna_uses_negative_transcript_coordinates(self):
        cases = [
            (Transcript("rrs", "+", ((1471845, 1473382),), seqid="chr1", biotype="rRNA"),
             1471659, "C", "T", "n.-187C>T"),
            (Transcript("glyU", "-", ((386203, 386274),), seqid="chr1", biotype="tRNA"),
             386432, "C", "G", "n.-158G>C"),
        ]
        for tx, pos, ref, alt, dna in cases:
            with self.subTest(transcript=tx.accession):
                output = StringIO()
                annotate_vcf([f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n"],
                             output, {"tx": tx})
                self.assertIn(f"|upstream_gene_variant||{tx.accession}|", output.getvalue())
                self.assertIn(f"|{dna}||||||", output.getvalue())

    def test_upstream_pseudogene_insertion(self):
        tx = Transcript("tx", "-", ((0, 3),), seqid="chr1", biotype="pseudogene")
        line = "chr1\t5\t.\tT\tTG\t.\t.\t.\n"
        for genome, expected in ((None, "n.-3_-2insC"), ({"chr1": "AAAATGGA"}, "n.-3dupC")):
            with self.subTest(genome=genome):
                output = StringIO()
                annotate_vcf([line], output, {"tx": tx}, genome)
                self.assertIn(f"TG|upstream_gene_variant||tx|tx||tx|||{expected}|",
                              output.getvalue())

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
            (Edit(97, "AC", ""), "tx:c.-15_-14delAC"),
            (Edit(99, "", "AC"), "tx:c.-14_-13insAC"),
        ]
        for edit, dna in cases:
            with self.subTest(edit=edit):
                self.assertEqual(annotate_variant(edit, self.plus), (dna, None, "upstream_gene_variant"))
                mirrored = Edit(1000 - edit.end, reverse_complement(edit.ref), reverse_complement(edit.alt))
                self.assertEqual(annotate_variant(mirrored, self.minus), (dna, None, "upstream_gene_variant"))
        self.assertEqual(annotate_variant(Edit(99, "AA", ""), self.plus), (None, None, "transcript_variant"))
        self.assertEqual(annotate_variant(Edit(100, "", "A"), self.plus), (None, None, "transcript_variant"))

    def test_upstream_duplication_on_both_strands(self):
        reference = "A" * 13 + "G" + "A" * 186 + "ATGGAATAA" + "A" * 291
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                start = 14 if strand == "+" else 486
                inserted = "G" if strand == "+" else "C"
                genome = reference if strand == "+" else reverse_complement(reference)
                low, high = (200, 209) if strand == "+" else (291, 300)
                tx = Transcript("tx", strand, ((low, high),), low, high, "chr1")
                edit = Edit(start, "", inserted)
                self.assertEqual(annotate_variant(edit, tx, reference=genome),
                                 ("tx:c.-187dupG", None, "upstream_gene_variant"))
                self.assertEqual(annotate_variant(edit, tx)[0], "tx:c.-187_-186insG")
                different = "C" if strand == "+" else "G"
                self.assertEqual(annotate_variant(Edit(start, "", different), tx, reference=genome)[0],
                                 "tx:c.-187_-186insC")
                output = StringIO()
                anchor = genome[start - 1]
                annotate_vcf([f"chr1\t{start}\t.\t{anchor}\t{anchor + inserted}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": genome})
                self.assertIn("|upstream_gene_variant||", output.getvalue())
                self.assertIn("|c.-187dupG|", output.getvalue())
                self.assertIn("|c.-187dupG||||||", output.getvalue())

    def test_upstream_insertion_omits_distance(self):
        # Rv1041c-style nontemplated/duplication forms share the same distance.
        reference = "A" * 13 + "T" + "A" * 86 + "ATGGAATAA" + "A" * 91
        for strand in ("+", "-"):
            genome = reference if strand == "+" else reverse_complement(reference)
            low, high = (100, 109) if strand == "+" else (91, 100)
            tx = Transcript("tx", strand, ((low, high),), low, high, "chr1")
            start = 14 if strand == "+" else 186
            for supplied_genome in (None, {"chr1": genome}):
                for transcript_insert in ("T", "G"):
                    with self.subTest(strand=strand, fasta=supplied_genome is not None,
                                      inserted=transcript_insert):
                        inserted = transcript_insert if strand == "+" else reverse_complement(transcript_insert)
                        anchor = genome[start - 1]
                        output = StringIO()
                        annotate_vcf([f"chr1\t{start}\t.\t{anchor}\t{anchor + inserted}\t.\t.\t.\n"],
                                     output, {"tx": tx}, supplied_genome)
                        ann = output.getvalue().strip().split("ANN=", 1)[1].split("|")
                        expected_dna = ("c.-87dupT" if supplied_genome is not None and transcript_insert == "T"
                                        else f"c.-87_-86ins{transcript_insert}")
                        self.assertEqual(ann[9], expected_dna)
                        self.assertEqual(ann[14], "")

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
        self.assertIn("G|coding_sequence_variant||coding|", output.getvalue())
        self.assertIn("G|upstream_gene_variant||tx|", output.getvalue())


if __name__ == "__main__":
    unittest.main()
