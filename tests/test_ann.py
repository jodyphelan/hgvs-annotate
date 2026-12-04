import unittest
from io import StringIO
from urllib.parse import unquote

from hgvs_annotate.ann import format_ann, impact
from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.gff import parse_gff
from hgvs_annotate.hgvs import Transcript
from hgvs_annotate.variants import reverse_complement


def annotations(vcf):
    rows = []
    for line in vcf.splitlines():
        if line.startswith("#"):
            continue
        for field in line.split("\t")[7].split(";"):
            if field.startswith("ANN="):
                rows.extend([[unquote(value) for value in entry.split("|")] for entry in field[4:].split(",")])
    return rows


class AnnTests(unittest.TestCase):
    def test_only_selected_ann_fields_are_populated(self):
        tx = Transcript("tx", "-", ((0, 4899),), 0, 4899, "chr1",
                        "Rv0107c", "ctpI", "Rv0107c", "protein_coding")
        entry = format_ann("GA", tx, "tx:c.4711dupT", "p.Ser1571fs",
                           "frameshift_variant", 187, 189, is_insertion=True)
        self.assertEqual(entry,
                         "GA|frameshift_variant||ctpI|Rv0107c||Rv0107c|||c.4711dupT|p.Ser1571fs|||||")
        fields = entry.split("|")
        self.assertEqual(len(fields), 16)
        self.assertEqual({i for i, value in enumerate(fields) if value}, {0, 1, 3, 4, 6, 9, 10})
        output = StringIO()
        annotate_vcf(["chr1\t4\t.\tG\tA,GT,<INS:ME:IS6110>\t.\t.\t.\n"], output,
                     {"tx": Transcript("tx", "+", ((0, 12),), 0, 12, "chr1")},
                     {"chr1": "ATGGAATGGTAA"})
        for row in annotations(output.getvalue()):
            self.assertEqual(len(row), 16)
            self.assertTrue(all(row[i] == "" for i in (2, 5, 7, 8, 11, 12, 13, 14, 15)))

    def test_exact_aftb_example(self):
        tx = Transcript("gene-Rv3805c", "-", ((4266952, 4268836),), 4266952, 4268836,
                        "NC_000962.3", "Rv3805c", "aftB", "transcript:Rv3805c", "protein_coding")
        self.assertEqual(format_ann("C", tx, "gene-Rv3805c:c.1190A>G", "p.Asp397Gly",
                                    "missense_variant", 4267646, 4267647),
                         'C|missense_variant||aftB|Rv3805c||transcript:Rv3805c|||c.1190A>G|p.Asp397Gly|||||')
        upstream = Transcript("gene-Rv3801c", "-", ((4261152, 4263066),), 4261152, 4263066,
                              "NC_000962.3", "Rv3801c", "fadD32", "transcript:Rv3801c")
        self.assertEqual(format_ann("C", upstream, "gene-Rv3801c:c.-4581A>G", None,
                                    "upstream_gene_variant", 4267646, 4267647),
                         'C|upstream_gene_variant||fadD32|Rv3801c||transcript:Rv3801c|||c.-4581A>G||||||')

    def test_gff_metadata_and_escaped_fields(self):
        models = parse_gff([
            "chr1\t.\tCDS\t1\t12\t.\t+\t0\tParent=gene-Rv1\n",
            "chr1\t.\tgene\t1\t12\t.\t+\t.\tID=gene-Rv1;locus_tag=Rv1;gene=a%7Cb%2Cc%3Bd%3De;gene_biotype=protein_coding\n",
            "chr1\t.\texon\t20\t30\t.\t+\t.\tParent=rna1\n",
            "chr1\t.\tmRNA\t20\t30\t.\t+\t.\tID=rna1;Parent=gene2;transcript_id=NM_1;transcript_biotype=lncRNA\n",
            "chr1\t.\tgene\t20\t30\t.\t+\t.\tID=gene2;Name=RNA\n",
        ])
        self.assertEqual(models["rna1"].gene_name, "RNA")
        self.assertEqual(models["rna1"].feature_id, "NM_1")
        self.assertEqual(models["rna1"].biotype, "lncRNA")
        output = StringIO()
        annotate_vcf(["chr1\t4\t.\tG\tA\t.\t.\t.\n"], output, models, upstream_distance=0)
        row = annotations(output.getvalue())[0]
        self.assertEqual(len(row), 16)
        self.assertEqual(row[3:8], ["a|b,c;d=e", "Rv1", "", "transcript:Rv1", ""])

    def test_headers_replacement_empty_values_and_samples(self):
        tx = Transcript("tx", "+", ((0, 12),), 0, 12, "chr1")
        vcf = ('##fileformat=VCFv4.2\n'
               '##INFO=<ID=ANN,Number=.,Type=String,Description="old">\n'
               '##INFO=<ID=HGVS,Number=.,Type=String,Description="old">\n'
               '##INFO=<ID=SO,Number=.,Type=String,Description="old">\n'
               '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
               'chr1\t4\t.\tG\tA,C\t60\tPASS\tDP=7;ANN=old;HGVS=old;SO=old\tGT:AD\t1/2:0,3,4\n'
               'chr2\t4\t.\tG\t<INV>\t.\t.\tANN=old;DP=8\n')
        output = StringIO()
        annotate_vcf(StringIO(vcf), output, {"tx": tx})
        result = output.getvalue()
        self.assertEqual(result.count("##INFO=<ID=ANN,"), 1)
        self.assertNotIn("HGVS=", result)
        self.assertNotIn("SO=", result)
        self.assertNotIn("old", result)
        self.assertIn("\tGT:AD\t1/2:0,3,4\n", result)
        self.assertTrue(result.endswith("\tDP=8\n"))
        rows = annotations(result)
        self.assertEqual([row[0] for row in rows], ["A", "C"])
        for row in rows:
            self.assertEqual(len(row), 16)
            self.assertEqual(row[10], "")
            self.assertEqual(row[15], "")
        repeated = StringIO()
        annotate_vcf(StringIO(result), repeated, {"tx": tx})
        self.assertEqual(result, repeated.getvalue())

    def test_empty_positions_and_rank_across_regions(self):
        for strand in ("+", "-"):
            tx = Transcript("tx", strand, ((100, 110), (200, 210)), 103, 207)
            pos = 105 if strand == "+" else 204
            row = format_ann("A", tx, "tx:c.3A>G", None, "coding_sequence_variant", pos, pos + 1).split("|")
            self.assertEqual(row[8], "")
            self.assertEqual(row[11:14], ["", "", ""])
            pos = 101 if strand == "+" else 208
            row = format_ann("A", tx, "tx:c.-2A>G", None, "5_prime_UTR_variant", pos, pos + 1).split("|")
            self.assertEqual(row[11:14], ["", "", ""])
            row = format_ann("A", tx, "tx:c.7+1A>G", None, "intron_variant", 150, 151).split("|")
            self.assertEqual(row[8], "")
            self.assertEqual(row[11:14], ["", "", ""])

    def test_normalized_insertion_hgvs_with_empty_positions(self):
        # Same coordinate shifts as ptrBa and ptrBb: the CG insertion moves
        # across the following C, becoming GC in transcript orientation.
        for length, insertion in (
            (711, 603),
            (1659, 104),
        ):
            cds = "ATG" + "A" * (insertion - 3) + "C" + "A" * (length - insertion - 4) + "TAA"
            for strand in ("+", "-"):
                with self.subTest(length=length, strand=strand):
                    tx = Transcript("tx", strand, ((0, length),), 0, length, "chr1")
                    reference = cds if strand == "+" else reverse_complement(cds)
                    start = insertion if strand == "+" else length - insertion
                    inserted = "CG"  # Reverse complement is also CG.
                    anchor = reference[start - 1]
                    record = f"chr1\t{start}\t.\t{anchor}\t{anchor + inserted}\t.\t.\t.\n"
                    output = StringIO()
                    annotate_vcf([record], output, {"tx": tx}, {"chr1": reference})
                    row = annotations(output.getvalue())[0]
                    self.assertEqual(row[9], f"c.{insertion + 1}_{insertion + 2}insGC")
                    self.assertEqual(row[11:14], ["", "", ""])
                    # Without sequence, positions also remain empty.
                    output = StringIO()
                    annotate_vcf([record], output, {"tx": tx})
                    row = annotations(output.getvalue())[0]
                    self.assertEqual(row[12], "")

    def test_normalized_deletion_hgvs_with_empty_positions(self):
        cds = "ATGAAAAAACCCTAA"
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                tx = Transcript("tx", strand, ((0, 15),), 0, 15, "chr1")
                reference = cds if strand == "+" else reverse_complement(cds)
                start = 3 if strand == "+" else 11
                anchor = reference[start - 1]
                output = StringIO()
                annotate_vcf([f"chr1\t{start}\t.\t{reference[start - 1:start + 1]}\t{anchor}\t.\t.\t.\n"],
                             output, {"tx": tx}, {"chr1": reference})
                row = annotations(output.getvalue())[0]
                self.assertEqual(row[9], "c.9delA")
                self.assertEqual(row[11:14], ["", "", ""])

    def test_impact_order_and_custom_protein_notation(self):
        self.assertEqual([impact(c) for c in ["transcript_ablation", "missense_variant", "synonymous_variant", "upstream_gene_variant"]],
                         ["HIGH", "MODERATE", "LOW", "MODIFIER"])
        tx = Transcript("tx", "+", ((0, 12),), 0, 12, "chr1")
        output = StringIO()
        annotate_vcf(["chr1\t6\t.\tA\tG,AT,<INS:ME:IS6110>\t.\t.\t.\n"], output,
                     {"tx": tx}, {"chr1": "ATGGAATGGTAA"})
        rows = annotations(output.getvalue())
        self.assertEqual([row[2] for row in rows], ["", "", ""])
        self.assertEqual([row[0] for row in rows], ["AT", "<INS:ME:IS6110>", "G"])
        self.assertIn("p.Glu2Glu", [row[10] for row in rows])
        mobile = next(row for row in rows if row[0] == "<INS:ME:IS6110>")
        self.assertEqual(mobile[9:11], ["c.6_7_ins[IS6110]", "p.0?"])
        self.assertTrue(all(len(row) == 16 for row in rows))


if __name__ == "__main__":
    unittest.main()
