# HGVS annotation tool for VCF files

> [!CAUTION]
> This project has been vibe coded but I am putting a lot of effort into ensuring the outputs of tool have been compared to snpEff and the HGVS specification for correctness. It is still under development, so I would not yet use it for production purposes.

This repository contains the code for a tool to annotate variants from a VCF with HGVS notation. It has been heavily inspired by snpEff but is not completely identical in output.

The main motivation for this was due to several limitations with snpEff (or maybe I never found out how to use snpEff properly!):
    
 * For bacterial genomes variants upstream of `dnaA` will sit at the end of the linearised chromosome sequence. snpEff can't annotate these correctly in relation to dnaA.
 * Retained start codons are not annotated correctly (e.g. p.Val1? for a initiator_codon_variant instead of p.Met1=)
 * The need to create a database instead of just being able to use a refereance fasta and gff file (minor inconvenience)
 * Lack of support for mobile element insertions (e.g. ALT=<INS:ME:IS6110> which should lead to a transcript ablation)
 * Incorrect HGVS (e.g. not placing indels to the most C-terminal location. See specific examples in [ANNOTATION_DIFFERENCES.md](docs/ANNOTATION_DIFFERENCES.md))
 * Incorrect sequence ontology terms (e.g. reporting a frameshift instead of a stop gained. See specific examples in [ANNOTATION_DIFFERENCES.md](docs/ANNOTATION_DIFFERENCES.md))


## Compatability with snpEff

Initially I had the plan to be completely compatible with the output of snpEff but since there will be annotation differences, I decided only to recreate part of the output. The main focus is getting the right HGVS and Sequence ontology variant type. vcf-hgvs will still produce the ANN INFO field with the same number of subfields but only the folliwing will be populated. 

This is the format of snpEff:

> ANN=Allele|Annotation|Annotation_Impact|Gene_Name|Gene_ID|Feature_Type|Feature_ID|Transcript_BioType|Rank|HGVS.c|HGVS.p|cDNA.pos/cDNA.length|CDS.pos/CDS.length|AA.pos/AA.length|Distance|ERRORS/WARNINGS/INFO

And these are the fields that are actually populated:

 * Allele
 * Annotation
 * Gene_Name
 * Gene_ID
 * HGVS.c
 * HGVS.p

## Annotating a VCF

Pass the GFF3 annotation with `--gff` and reference FASTA with `--fasta`. The repository includes an
example GFF, FASTA, and VCF in `python/example_data/`.

```sh
cat input.vcf | vcf-hgvs --gff annotations.gff --fasta genome.fasta > annotated.vcf
vcf-hgvs --gff annotations.gff --fasta genome.fasta input.vcf > annotated.vcf
vcf-hgvs --gff annotations.gff --fasta genome.fasta input.vcf.gz > annotated.vcf
```

Omit the input path or use `-` to read a plain-text VCF from stdin.
Existing commands can still specify the input path with `--vcf`.


## Citing this tool

If you want to use this tool, please cite the original snpEff tool which was used as inspiration for this.
