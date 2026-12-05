import unittest
from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from hgvs_annotate.cli import annotate_vcf, main
from hgvs_annotate.hgvs import Transcript


class CircularTests(unittest.TestCase):
    def test_rv0001_example(self):
        tx = Transcript("gene-Rv0001", "+", ((0, 1524),), 0, 1524, "NC_000962.3")
        line = ("NC_000962.3\t4411522\t.\tG\tC\t60\t.\t"
                "QNAME=NC_000962.3;QSTART=4411522;QSTRAND=+\tGT:AD\t1/1:0,100\n")
        output = StringIO()
        annotate_vcf([line], output, {"tx": tx}, circular_lengths={"NC_000962.3": 4411532})
        self.assertIn("|c.-11G>C||||||", output.getvalue())
        self.assertIn("ANN=C|upstream_gene_variant||gene-Rv0001|", output.getvalue())
        self.assertIn("QSTART=4411522;QSTRAND=+", output.getvalue())
        self.assertTrue(output.getvalue().endswith("\tGT:AD\t1/1:0,100\n"))

    def test_window_both_strands_and_disabled(self):
        for strand, exons, cds, positions in [
            ("+", ((2, 20),), (4, 20), [97, 98, 100]),
            ("-", ((80, 98),), (80, 96), [4, 3, 1]),
        ]:
            tx = Transcript("tx", strand, exons, *cds, "chr1")
            lines = [f"chr1\t{pos}\t.\tG\tC\t.\t.\t.\n" for pos in positions]
            output = StringIO()
            annotate_vcf(lines, output, {"tx": tx}, upstream_distance=5, circular_lengths={"chr1": 100})
            records = output.getvalue().splitlines()
            self.assertNotIn("ANN=", records[0])
            self.assertIn("c.-7", records[1])  # Five upstream bases plus two UTR bases.
            self.assertIn("c.-5", records[2])
            self.assertIn("C>G" if strand == "-" else "G>C", records[1])
            for distance, lengths in [(0, {"chr1": 100}), (5, {}), (5, {"other": 100})]:
                output = StringIO()
                annotate_vcf(lines, output, {"tx": tx}, upstream_distance=distance, circular_lengths=lengths)
                self.assertNotIn("ANN=", output.getvalue())

    def test_wrapped_variant_types_and_reference_check(self):
        tx = Transcript("tx", "+", ((0, 9),), 0, 9, "chr1")
        for ref, alt, info, dna in [
            ("A", "AT", ".", "c.-3_-2insT"),
            ("AAA", "A", ".", "c.-2_-1delAA"),
            ("A", "<DEL>", "END=100", "c.-2_-1del"),
            ("A", "<INS:ME:IS6110>", ".", "c.-3_-2_ins[IS6110]"),
        ]:
            output = StringIO()
            annotate_vcf([f"chr1\t98\t.\t{ref}\t{alt}\t.\t.\t{info}\n"], output,
                         {"tx": tx}, {"chr1": "A" * 100}, circular_lengths={"chr1": 100})
            self.assertIn(dna, output.getvalue())
            self.assertIn("upstream_gene_variant", output.getvalue())
        with self.assertRaisesRegex(ValueError, "Reference allele"):
            annotate_vcf(["chr1\t98\t.\tG\tC\t.\t.\t.\n"], StringIO(),
                         {"tx": tx}, {"chr1": "A" * 100}, circular_lengths={"chr1": 100})

    def test_multiple_models_and_no_duplicates(self):
        models = {
            "first": Transcript("first", "+", ((0, 9),), 0, 9, "chr1"),
            "last": Transcript("last", "+", ((90, 100),), 90, 99, "chr1"),
            "rna": Transcript("rna", "+", ((0, 9),), seqid="chr1"),
        }
        output = StringIO()
        annotate_vcf(["chr1\t98\t.\tA\tG\t.\t.\t.\n"], output, models,
                     circular_lengths={"chr1": 100})
        result = output.getvalue()
        self.assertIn("G|upstream_gene_variant||first|", result)
        self.assertIn("G|coding_sequence_variant||last|", result)
        self.assertIn('G|upstream_gene_variant||rna|rna||rna|||n.-3A>G||||||', result)
        self.assertEqual(result.count("G|coding_sequence_variant||last|"), 1)

    def test_cli_circular_default_and_linear(self):
        with TemporaryDirectory(dir=Path(__file__).parent) as directory:
            gff, vcf = Path(directory) / "test.gff", Path(directory) / "test.vcf"
            gff.write_text("##sequence-region chr1 1 100\n"
                           "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=tx\n"
                           "chr1\ttest\tCDS\t1\t9\t.\t+\t0\tParent=tx\n")
            vcf.write_text("chr1\t98\t.\tA\tG\t.\t.\t.\n")
            fasta = Path(directory) / "test.fasta"
            fasta.write_text(">chr1\n" + "ATGGAATAA" + "A" * 91 + "\n")
            for flags in ([], ["--linear"]):
                output = StringIO()
                with patch("sys.argv", ["annotate.py", "--gff", str(gff), "--fasta", str(fasta), str(vcf)] + flags):
                    with redirect_stdout(output), redirect_stderr(StringIO()):
                        main()
                self.assertEqual("upstream_gene_variant" in output.getvalue(), not flags)


if __name__ == "__main__":
    unittest.main()
