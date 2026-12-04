# Minimal Python HGVS annotation

> [!CAUTION]
> This project has been vibe coded - I have validated the output of the tool against snpEff but just so you know.

This repository contains the code for a tool to annotate variants from a VCF with HGVS notation. It has been heavily inspired by snpEff but is not completely identical in output.

The main motivation for this was due to several limitations with snpEff (or potentially I never found out how to use snpEff properly!):
    
 * Variants upstream of `dnaA` will sit at the end of the linearised chromosome sequence. snpEff can't annotate these correctly in relation to dnaA.
 * Retained start codons are not annotated correctly (e.g. p.Val1? for a initiator_codon_variant instead of p.Met1=)
 * The need to create a database instead of just being able to use a refereance fasta and gff file (minor inconvenience)
 * Lack of support for mobile element insertions (e.g. ALT=<INS:ME:IS6110>)
 * Incorrect HGVS (e.g. not placing indels to the most C-terminal location. See specific examples in [ANNOTATION_DIFFERENCES.md](docs/ANNOTATION_DIFFERENCES.md))
 * Incorrect sequence ontology terms (e.g. reporting a frameshift instead of a stop gained. See specific examples in [ANNOTATION_DIFFERENCES.md](docs/ANNOTATION_DIFFERENCES.md))

## Annotating a VCF

```sh
vcf-hgvs --vcf example_data/test.vcf --gff annotations.gff --fasta genome.fasta > annotated.vcf
```
