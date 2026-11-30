import unittest
from io import StringIO
from urllib.parse import unquote

from hgvs_annotate.ann import format_ann, impact
from hgvs_annotate.cli import annotate_vcf
from hgvs_annotate.gff import parse_gff
from hgvs_annotate.hgvs import Transcript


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
    def test_exact_aftb_example(self):
        tx = Transcript("gene-Rv3805c", "-", ((4266952, 4268836),), 4266952, 4268836,
                        "NC_000962.3", "Rv3805c", "aftB", "transcript:Rv3805c", "protein_coding")
        self.assertEqual(format_ann("C", tx, "gene-Rv3805c:c.1190A>G", "p.Asp397Gly",
                                    "missense_variant", 4267646, 4267647),
                         "C|missense_variant|MODERATE|aftB|Rv3805c|transcript|transcript:Rv3805c|protein_coding|1/1|c.1190A>G|p.Asp397Gly|1190/1884|1190/1884|397/627||")
        upstream = Transcript("gene-Rv3801c", "-", ((4261152, 4263066),), 4261152, 4263066,
                              "NC_000962.3", "Rv3801c", "fadD32", "transcript:Rv3801c")
        self.assertEqual(format_ann("C", upstream, "gene-Rv3801c:c.-4581A>G", None,
                                    "upstream_gene_variant", 4267646, 4267647),
                         "C|upstream_gene_variant|MODIFIER|fadD32|Rv3801c|transcript|transcript:Rv3801c|protein_coding||c.-4581A>G|||||4581|")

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
        self.assertEqual(row[3:8], ["a|b,c;d=e", "Rv1", "transcript", "transcript:Rv1", "protein_coding"])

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

    def test_positions_rank_utrs_introns_and_reverse_strand(self):
        for strand in ("+", "-"):
            tx = Transcript("tx", strand, ((100, 110), (200, 210)), 103, 207)
            pos = 105 if strand == "+" else 204
            row = format_ann("A", tx, "tx:c.3A>G", None, "coding_sequence_variant", pos, pos + 1).split("|")
            self.assertEqual(row[8], "1/2")
            self.assertEqual(row[11:14], ["6/20", "3/14", "1/3"])
            pos = 101 if strand == "+" else 208
            row = format_ann("A", tx, "tx:c.-2A>G", None, "5_prime_UTR_variant", pos, pos + 1).split("|")
            self.assertEqual(row[11:14], ["2/20", "", ""])
            row = format_ann("A", tx, "tx:c.7+1A>G", None, "intron_variant", 150, 151).split("|")
            self.assertEqual(row[8], "1/1")
            self.assertEqual(row[11:14], ["", "", ""])

    def test_impact_order_and_custom_protein_notation(self):
        self.assertEqual([impact(c) for c in ["transcript_ablation", "missense_variant", "synonymous_variant", "upstream_gene_variant"]],
                         ["HIGH", "MODERATE", "LOW", "MODIFIER"])
        tx = Transcript("tx", "+", ((0, 12),), 0, 12, "chr1")
        output = StringIO()
        annotate_vcf(["chr1\t6\t.\tA\tG,AT,<INS:ME:IS6110>\t.\t.\t.\n"], output,
                     {"tx": tx}, {"chr1": "ATGGAATGGTAA"})
        rows = annotations(output.getvalue())
        self.assertEqual([row[2] for row in rows], ["HIGH", "HIGH", "LOW"])
        self.assertIn("p.Glu2Glu", [row[10] for row in rows])
        mobile = next(row for row in rows if row[0] == "<INS:ME:IS6110>")
        self.assertEqual(mobile[9:11], ["c.6_7_ins[IS6110]", "p.0?"])
        self.assertTrue(all(len(row) == 16 for row in rows))


if __name__ == "__main__":
    unittest.main()
