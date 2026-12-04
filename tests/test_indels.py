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
            (Edit(3, "GAA", ""), "tx:c.4_6delGAA", "p.Glu2del", "conservative_inframe_deletion"),
            (Edit(6, "", "CCC"), "tx:c.6_7insCCC", "p.Glu2_Trp3insPro", "conservative_inframe_insertion"),
            (Edit(3, "G", ""), "tx:c.4delG", "p.Glu2fs", "frameshift_variant"),
            (Edit(3, "", "A"), "tx:c.3_4insA", "p.Glu2fs", "frameshift_variant"),
            (Edit(0, "ATG", ""), "tx:c.1_3delATG", "p.Met1?", "start_lost"),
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
        self.assertEqual(annotate_variant(Edit(3, "", "C"), transcript, cds)[1:],
                         ("p.Glu2fs", "frameshift_variant"))
        self.assertEqual(annotate_variant(Edit(3, "", "T"), transcript, cds)[1:],
                         ("p.Glu2*", "stop_gained"))

    def test_insertion_before_stop_uses_ter_in_protein_label(self):
        cds = "ATGGAATAA"
        transcript = Transcript("tx", "+", ((0, len(cds)),), 0, len(cds))
        self.assertEqual(annotate_variant(Edit(6, "", "CCC"), transcript, cds)[1],
                         "p.Ter3Proext*2")

    def test_immediate_stop_deletion_on_both_strands(self):
        # PE_PGRS25 context: GGG CTG ATC becomes GGC TGA TC after deletion.
        cds = "ATGGGGCTGATCTAA"
        length = len(cds)
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                tx = Transcript("tx", strand, ((0, length),), 0, length, "chr1")
                reference = cds if strand == "+" else reverse_complement(cds)
                edit = Edit(5, "G", "")
                if strand == "-":
                    edit = Edit(length - edit.end, "C", "")
                self.assertEqual(annotate_variant(edit, tx, cds, reference)[1:],
                                 ("p.Leu3*", "stop_gained"))
                self.assertEqual(annotate_variant(edit, tx)[1:],
                                 (None, "frameshift_variant"))
                anchor = reference[edit.start - 1]
                output = StringIO()
                annotate_vcf([f"chr1\t{edit.start}\t.\t{anchor + edit.ref}\t{anchor}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": reference})
                self.assertIn("|stop_gained||", output.getvalue())
                self.assertIn("|p.Leu3*|", output.getvalue())

    def test_repeat_shifting_and_duplication(self):
        cds = "ATGAAAAAACCCTAA"
        plus = Transcript("tx", "+", ((0, 15),), 0, 15)
        minus = Transcript("tx", "-", ((0, 15),), 0, 15)
        for edit, expected in [(Edit(3, "A", ""), "tx:c.9delA"), (Edit(3, "", "A"), "tx:c.9dupA")]:
            with self.subTest(edit=edit):
                self.assertEqual(annotate_variant(edit, plus, reference=cds)[0], expected)
                mirrored = Edit(15 - edit.end, reverse_complement(edit.ref), reverse_complement(edit.alt))
                self.assertEqual(annotate_variant(mirrored, minus, reference=reverse_complement(cds))[0], expected)

    def test_inframe_protein_duplication(self):
        cds = "ATGGAATGGCCTTAA"
        transcript = Transcript("tx", "+", ((0, 15),), 0, 15)
        result = annotate_variant(Edit(6, "", "GAA"), transcript, cds, cds)
        self.assertEqual(result, ("tx:c.4_6dupGAA", "p.Glu2dup", "conservative_inframe_insertion"))

    def test_disruptive_inframe_duplication_on_both_strands(self):
        cds = "ATG" + "AAA" * 125 + "GCTCCTTAA"
        length = len(cds)
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                tx = Transcript("tx", strand, ((0, length),), 0, length, "chr1")
                reference = cds if strand == "+" else reverse_complement(cds)
                start = 380 if strand == "+" else length - 380
                inserted = "AGC" if strand == "+" else "GCT"
                edit = Edit(start, "", inserted)
                self.assertEqual(annotate_variant(edit, tx, cds, reference),
                                 ("tx:c.378_380dupAGC", "p.Ala127dup", "disruptive_inframe_insertion"))
                self.assertEqual(annotate_variant(edit, tx)[2], "disruptive_inframe_insertion")
                anchor = reference[start - 1]
                output = StringIO()
                annotate_vcf([f"chr1\t{start}\t.\t{anchor}\t{anchor + inserted}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": reference})
                self.assertIn("|disruptive_inframe_insertion||", output.getvalue())
                self.assertIn("|c.378_380dupAGC|p.Ala127dup|", output.getvalue())

    def test_conservative_duplication_on_both_strands(self):
        duplicated = "CCGGTGGACCCGGTGGAC"
        cds = "ATG" + "AAA" * 17 + duplicated + "TTTTAA"
        length = len(cds)
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                tx = Transcript("tx", strand, ((0, length),), 0, length, "chr1")
                reference = cds if strand == "+" else reverse_complement(cds)
                start = 72 if strand == "+" else length - 72
                inserted = duplicated if strand == "+" else reverse_complement(duplicated)
                result = annotate_variant(Edit(start, "", inserted), tx, cds, reference)
                self.assertEqual(result, ("tx:c.55_72dupCCGGTGGACCCGGTGGAC",
                                          "p.Pro19_Asp24dup", "conservative_inframe_insertion"))
                output = StringIO()
                anchor = reference[start - 1]
                annotate_vcf([f"chr1\t{start}\t.\t{anchor}\t{anchor + inserted}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": reference})
                self.assertIn("|conservative_inframe_insertion||", output.getvalue())
                self.assertIn("|c.55_72dupCCGGTGGACCCGGTGGAC|p.Pro19_Asp24dup|", output.getvalue())

    def test_inframe_insertion_codon_phases(self):
        cds = "ATGGAACCTTAA"
        tx = Transcript("tx", "+", ((0, 12),), 0, 12)
        for start, inserted, expected in [
            (3, "CCC", "conservative_inframe_insertion"),
            (4, "CCC", "disruptive_inframe_insertion"),
            (5, "CCC", "disruptive_inframe_insertion"),
            (4, "AAG", "conservative_inframe_insertion"),  # GAA remains the leading codon.
        ]:
            self.assertEqual(annotate_variant(Edit(start, "", inserted), tx, cds)[2], expected)

    def test_disruptive_inframe_deletion_on_both_strands(self):
        cds = "ATG" + "AAA" * 430 + "GGCGGACCTTAA"
        length = len(cds)
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                tx = Transcript("tx", strand, ((0, length),), 0, length, "chr1")
                reference = cds if strand == "+" else reverse_complement(cds)
                start = 1295 if strand == "+" else length - 1298
                deleted = "CGG" if strand == "+" else "CCG"
                edit = Edit(start, deleted, "")
                self.assertEqual(annotate_variant(edit, tx, cds, reference),
                                 ("tx:c.1296_1298delCGG", "p.Gly433del", "disruptive_inframe_deletion"))
                self.assertEqual(annotate_variant(edit, tx)[2], "disruptive_inframe_deletion")
                output = StringIO()
                anchor = reference[start - 1]
                annotate_vcf([f"chr1\t{start}\t.\t{anchor + deleted}\t{anchor}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": reference})
                self.assertIn("|disruptive_inframe_deletion||", output.getvalue())
                self.assertIn("|c.1296_1298delCGG|p.Gly433del|", output.getvalue())

    def test_inframe_deletion_codon_phases(self):
        cds = "ATGGAACCTTAA"
        tx = Transcript("tx", "+", ((0, 12),), 0, 12)
        for start, expected in [(3, "conservative_inframe_deletion"), (4, "disruptive_inframe_deletion"),
                                (5, "disruptive_inframe_deletion")]:
            self.assertEqual(annotate_variant(Edit(start, cds[start:start + 3], ""), tx, cds)[2], expected)
        repeated = "ATGGAAGAATAA"
        self.assertEqual(annotate_variant(Edit(4, "AAG", ""), tx, repeated)[2], "conservative_inframe_deletion")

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
        self.assertEqual(result, ("tx:c.4_6delinsCCCTTT", "p.Glu2delinsProPhe", "conservative_inframe_insertion"))
        with self.assertRaisesRegex(ValueError, "Reference allele"):
            annotate_variant(Edit(3, "CCC", ""), transcript, cds, cds)

    def test_synonymous_replacement_on_both_strands(self):
        # PE_PGRS38 replacement: GGC GGC becomes GGT GGG (Gly Gly).
        cds = "ATGGGCGGCTAA"
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                tx = Transcript("tx", strand, ((0, 12),), 0, 12, "chr1")
                reference = cds if strand == "+" else reverse_complement(cds)
                edit = Edit(5, "CGGC", "TGGG")
                if strand == "-":
                    edit = Edit(12 - edit.end, reverse_complement(edit.ref), reverse_complement(edit.alt))
                self.assertEqual(annotate_variant(edit, tx, cds, reference),
                                 ("tx:c.6_9delinsTGGG", "p.=", "synonymous_variant"))
                self.assertEqual(annotate_variant(edit, tx)[1:],
                                 (None, "protein_altering_variant"))
                output = StringIO()
                annotate_vcf([f"chr1\t{edit.start + 1}\t.\t{edit.ref}\t{edit.alt}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": reference})
                self.assertIn("|synonymous_variant||", output.getvalue())
                self.assertIn("|c.6_9delinsTGGG|p.=|", output.getvalue())

    def test_protein_changing_replacement_retains_consequence(self):
        cds = "ATGGGCGGCTAA"
        tx = Transcript("tx", "+", ((0, 12),), 0, 12)
        result = annotate_variant(Edit(5, "CGGC", "TCCC"), tx, cds)
        self.assertNotEqual(result[1], "p.=")
        self.assertEqual(result[2], "protein_altering_variant")

    def test_regions_and_boundary_events(self):
        transcript = Transcript("tx", "+", ((0, 10), (20, 30)), 3, 27)
        self.assertEqual(annotate_variant(Edit(1, "A", ""), transcript)[2], "5_prime_UTR_variant")
        self.assertEqual(annotate_variant(Edit(28, "A", ""), transcript)[2], "3_prime_UTR_variant")
        self.assertEqual(annotate_variant(Edit(15, "AA", ""), transcript)[1:], (None, "intron_variant"))
        self.assertEqual(annotate_variant(Edit(9, "A" * 12, ""), transcript)[1:], (None, "transcript_variant"))
        self.assertEqual(annotate_variant(Edit(29, "AA", ""), transcript), (None, None, "transcript_variant"))
        self.assertEqual(annotate_variant(Edit(10, "", "A"), transcript)[1:], (None, "transcript_variant"))

    def test_vcf_insertions_at_transcript_boundaries_are_omitted(self):
        for strand in ("+", "-"):
            for upstream in (0, 5000):
                for alt in ("AC", "<INS:ME:IS6110>"):
                    with self.subTest(strand=strand, upstream=upstream, alt=alt):
                        tx = Transcript("tx", strand, ((10, 30),), 10, 30, "chr1")
                        output = StringIO()
                        annotate_vcf([f"chr1\t{pos}\t.\tA\t{alt}\t.\t.\tDP=5\n"
                                      for pos in (10, 30)], output, {"tx": tx},
                                     upstream_distance=upstream)
                        self.assertNotIn("ANN=", output.getvalue())
                        self.assertEqual(output.getvalue().count("DP=5"), 2)

    def test_ppe47_ppe48_boundary_insertion(self):
        models = {
            "PPE47": Transcript("PPE47", "-", ((3379375, 3380452),), seqid="chr1"),
            "PPE48": Transcript("PPE48", "-", ((3380439, 3380682),), seqid="chr1"),
        }
        reference = "A" * 3380427 + "TATCCGCACTGGCTGCACCAACCAC" + "A" * 230
        output = StringIO()
        annotate_vcf(["chr1\t3380439\t.\tG\tGC\t.\t.\t.\n"], output,
                     models, {"chr1": reference})
        result = output.getvalue()
        self.assertIn("|non_coding_transcript_exon_variant||PPE47|", result)
        self.assertIn("|n.13dupG|", result)
        self.assertNotIn("PPE48", result)

    def test_vcf_indels_and_overlap_after_anchor(self):
        transcript = Transcript("tx", "+", ((3, 15),), 3, 15, "chr1")
        output = StringIO()
        annotate_vcf([
            "chr1\t3\t.\tCATG\tC\t.\tPASS\t.\n",
            "chr1\t6\t.\tG\tGCCC,<DUP>\t.\tPASS\t.\n",
        ], output, {"tx": transcript})
        result = output.getvalue()
        self.assertIn("|c.1_3delATG||", result)
        self.assertIn("|c.3_4insCCC||", result)
        self.assertIn("ANN=GCCC|conservative_inframe_insertion||tx|", result)
        self.assertNotIn("<DUP>|", result)


if __name__ == "__main__":
    unittest.main()
