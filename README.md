# Minimal Python HGVS annotation

For implementation history, design decisions, and development context, see
[AGENT_CONTEXT.md](AGENT_CONTEXT.md).

## Annotating a VCF

Install from the repository root, then activate the environment in each terminal:

```sh
python3 -m venv python/.venv
source python/.venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ./python
vcf-hgvs-annotate --help
```

The console command is created during installation; merely declaring it in
`pyproject.toml` does not put it on PATH. An editable installation picks up source
changes automatically. Reinstall after changing console-script metadata.

From the `python/` directory, after installation:

```sh
vcf-hgvs-annotate --vcf example_data/test.vcf > annotated.vcf
vcf-hgvs-annotate --vcf example_data/test.vcf --gff annotations.gff --fasta genome.fasta > annotated.vcf
```

The source checkout defaults to the H37Rv GFF in `example_data/`.
Example data is not installed with the package; supply `--gff` for wheel installations.
Use `--gff` for another genome. Chromosome names must match exactly across VCF,
GFF, and FASTA. Plain-text inputs are supported. Output is VCF on standard output,
with SnpEff-compatible `ANN` entries for each supported ALT and overlapping
transcript model. Existing `ANN` and legacy `HGVS`/`SO` headers and values are
replaced; other INFO fields and sample columns are preserved. Reserved characters
inside subfields are percent-encoded, except that protein HGVS preserves literal
equals signs as requested (e.g. `p.Met1=`).

Each comma-separated ANN entry has these 16 pipe-separated fields:

```text
Allele|Annotation|Annotation_Impact|Gene_Name|Gene_ID|Feature_Type|Feature_ID|Transcript_BioType|Rank|HGVS.c|HGVS.p|cDNA.pos/cDNA.length|CDS.pos/CDS.length|AA.pos/AA.length|Distance|ERRORS/WARNINGS/INFO
```

Unavailable fields are empty. Entries are ordered by impact (`HIGH`, `MODERATE`,
`LOW`, `MODIFIER`), preserving allele/model traversal order within each impact.
Gene names and IDs come from GFF gene metadata; bacterial gene-linked CDS models
use the locus tag as Gene_ID and `transcript:<locus_tag>` as Feature_ID.
Explicit transcripts use their `transcript_id` or GFF ID. Biotypes come from
transcript/gene metadata, falling back to `protein_coding` or `non_coding`.
Explicit Python models without metadata use their accession as the identifier.

DNA HGVS in ANN omits the accession; both API and ANN protein HGVS omit prediction parentheses,
matching SnpEff presentation. Rank is exon or intron rank in transcript order.
Positions are one-based; protein length excludes the terminal stop codon under
the complete-CDS assumption. Positions use the first affected base in transcript
order (the first flank for insertions). Unresolved cross-boundary positions are
left empty. Upstream Distance counts bases from the transcript's 5′ end,
including circular wrapping. The final messages field is currently empty.

For example, the local H37Rv model gives:

```text
ANN=C|missense_variant|MODERATE|aftB|Rv3805c|transcript|transcript:Rv3805c|protein_coding|1/1|c.1190A>G|p.Asp397Gly|1190/1884|1190/1884|397/627||
```

This is output-format compatibility; the supported predictions remain the subset
described below, including custom mobile-element disruption annotations.
With FASTA, coding substitutions are classified
as `missense_variant`, `synonymous_variant`, `stop_gained`, `stop_lost`,
`stop_retained_variant`, or `start_lost`. Without FASTA, they receive the broader
`coding_sequence_variant` term. UTR and intronic positions receive
`5_prime_UTR_variant`, `3_prime_UTR_variant`, or `intron_variant` without sequence.
One term is returned per allele/model; splice effects are not predicted.

### Upstream changes

Variants within 5,000 bases of a model's 5′ end receive `upstream_gene_variant`.
The window is strand-aware: lower genomic coordinates on `+`, higher on `-`.
Change the distance or disable upstream annotations with:

```sh
vcf-hgvs-annotate --vcf example_data/test.vcf --upstream 1000 > annotated.vcf
vcf-hgvs-annotate --vcf example_data/test.vcf --upstream 0 > annotated.vcf
```

Upstream substitutions and indels get DNA descriptions using SnpEff's extended
`c.-` coordinate convention, with no protein prediction. For a model with no
5′ UTR, the base immediately upstream is `c.-1`; otherwise the coordinate also
includes the spliced 5′ UTR length. Bases inside the annotated 5′ UTR retain
`5_prime_UTR_variant`. The same variant may be coding for one model and upstream
of another, and both annotations are retained.

The window is measured from the first/last exon, not from the CDS if a UTR is
present. For bacterial CDS-only models, the model starts at the CDS boundary;
this does not identify an experimentally determined transcription start site.
There is no downstream annotation. Upstream
indels are not repeat-normalized; events spanning the transcript boundary retain
the broader `transcript_variant` annotation. Window selection uses any overlap
of the edit span (both flanking bases for an insertion).

The CLI treats references as circular by default where their full length is
known. Lengths come from GFF `##sequence-region` directives starting at 1;
supplied FASTA lengths take precedence. Contigs without a known length retain
linear annotation. Use `--linear` to disable wrapping for linear references,
or `--upstream 0` to disable all upstream annotations.

An upstream window crossing the origin includes positions at the opposite end
of the contig, on either strand. This applies to every model within the window,
not just the first gene. For the H37Rv chromosome (4,411,532 bases), the supplied
`POS=4411522 REF=G ALT=C` example includes:

```text
ANN=C|upstream_gene_variant|MODIFIER|dnaA|Rv0001|transcript|transcript:Rv0001|protein_coding||c.-11G>C|||||11|
```

Other overlapping/upstream models are retained. The Python API enables wrapping
with `annotate_vcf(..., circular_lengths={"NC_000962.3": 4411532})`; omitting
that mapping keeps its existing linear behavior. Only upstream windows wrap:
origin-spanning gene models and variants with wrapped endpoints are not supported.
Wrapped substitutions, indels, mobile insertions, and symbolic deletions use
the existing upstream formatting and do not produce protein predictions.

The same functionality is available as
`annotate_consequence_snv(pos, ref, alt, transcript, cds_sequence=None)` in `hgvs.py`.
It shares the protein predictor's strand handling, codon translation, and scope.

Without `--fasta`, the protein field is empty except for whole-transcript deletions
and coding mobile-element insertions,
which can be reported as `p.0?` from coordinates alone.
With FASTA, CDS sequences are extracted and spliced on the transcript strand.
Intronic/UTR protein annotations remain empty. Symbolic alleles other than `<DEL>` and `<INS:ME:NAME>`, ambiguous alleles,
and variants outside the loaded models receive no HGVS annotation; records are
still retained. This uses the simple SNV predictor's existing assumptions,
including complete CDSs and NCBI translation table 11 for protein predictions.

## Python API

Dependency-free Python 3.9+ implementation of DNA HGVS for substitutions and
small indels in an explicitly supplied coding transcript. Handles both strands,
spliced coding coordinates, 5′/3′ UTRs, and intronic offsets. The coordinate rules
follow SnpEff's `HgvsDna.posExon` and `posIntron`.

From this directory:

```python
from hgvs_annotate.hgvs import Transcript, annotate_snv

transcript = Transcript(
    accession="example.1",
    strand="+",
    exons=((100, 110), (201, 211)),
    cds_start=105,
    cds_end=208,
)
print(annotate_snv(201, "A", "G", transcript))  # example.1:c.6A>G
```

Coordinates are **zero-based**, with **exclusive ends** for exon and CDS
intervals. CDS bounds are genomic bounds including the stop codon, regardless
of strand. Exons may be supplied in any order. Alleles use the genomic forward
strand; the function complements them for a negative-strand transcript. For a
VCF SNV, pass `POS - 1`.

Supply valid, non-overlapping exons, exonic CDS endpoints, and A/C/G/T alleles
matching the reference on the transcript's chromosome. This module does not
load reference sequences or validate transcript annotations. It does not
select downstream-only variants. Coding coordinates extend outside the transcript
for upstream variants and deletion endpoints. No third-party `hgvs` package is required.

## Loading transcripts from GFF3

```python
from hgvs_annotate.gff import load_gff
from hgvs_annotate.hgvs import annotate_snv

transcripts = load_gff("../tests/integration/gff3/AT5G66790.gff3")
transcript = transcripts["AT5G66790.1"]
print(transcript.seqid)  # 5
print(annotate_snv(180, "A", "G", transcript))  # AT5G66790.1:c.1A>G
```

`load_gff` accepts a path; `parse_gff` accepts an iterable of text lines, such as
an already-open file. Both return a dictionary keyed by decoded GFF3 transcript
ID. The HGVS accession uses the transcript's `transcript_id` attribute when
present, otherwise its ID. Chromosome/contig is retained in `Transcript.seqid`;
callers must match the variant's chromosome before annotating.

The loader joins exon and CDS records through `Parent`, including multiple
parents, and accepts features in any order. GFF3's one-based inclusive intervals
are converted to zero-based half-open intervals. Comments are ignored and parsing
stops at `##FASTA`. Parents with both exon and CDS records are returned.
For bacterial-style records where CDS features point directly to a `gene` and
there are no exons, the loader uses the CDS intervals as exons. These coding-only
models are keyed by gene ID (e.g. `gene-Rv0001`); UTRs are not inferred from gene
bounds. Exon-based models without CDS records are retained as noncoding
transcripts. RNA feature records (including tRNA, rRNA, ncRNA, and lnc_RNA)
supply transcript accession metadata. Other parents without explicit exons are
skipped; RNA feature bounds alone are not used to infer exons.

### Noncoding transcripts

Exonic substitutions and indels in transcripts without a CDS receive
`non_coding_transcript_exon_variant`. Their DNA annotations use `n.` coordinates
starting at 1 at the transcript's 5′ end, counting spliced exonic bases, on either
strand. For example:

```text
Annotation=non_coding_transcript_exon_variant; HGVS.c=n.2C>T; HGVS.p=(empty)
```

Noncoding models never produce protein annotations, including when FASTA is
supplied. Intronic changes retain `intron_variant` and transcript-relative
intronic offsets. Cross-exon indels retain the broader `transcript_variant`.
Upstream variants still receive `upstream_gene_variant`, but have no DNA HGVS
because upstream positions are outside the noncoding transcript reference.
Existing UTR annotations in coding transcripts are unchanged.

In the Python API, create a noncoding model by omitting `cds_start` and `cds_end`
(both default to `None`). `transcript.is_coding` distinguishes the two model types.
This assumes a complete annotation: a transcript with missing CDS records is
treated as noncoding, not as a partially annotated coding transcript.

Assumes complete coding transcripts whose CDS includes the stop codon, following
the [GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md).
Internal CDS phases are not trimmed: those bases complete codons split across
exons. Partial CDSs, translation exceptions, separate stop-codon conventions,
GTF/GFF2, and other exon inference are outside this minimal loader's scope. Sequence
loading remains separate; protein annotation still needs a supplied spliced CDS.

## Protein HGVS

Pass the spliced CDS sequence in transcript orientation (5′ to 3′, including the
stop codon). It must match the supplied transcript's CDS bounds. Alleles still
use the genomic forward strand, even for a negative-strand transcript.

```python
from hgvs_annotate.hgvs import Transcript, annotate_protein_snv

transcript = Transcript("example.1", "+", ((100, 112),), 100, 112)
cds = "ATGGAATGGTAA"  # Met, Glu, Trp, stop
print(annotate_protein_snv(103, "G", "A", transcript, cds))  # p.Glu2Lys
print(annotate_protein_snv(105, "A", "G", transcript, cds))  # p.Glu2Glu
print(annotate_protein_snv(107, "G", "A", transcript, cds))  # p.Trp3Ter
```

Supports missense, synonymous, stop-gained, start-lost (`p.Met1?`), and
stop-lost (`p.Ter4GlnextTer?`) substitutions. Stop-loss extension length is
unknown because the CDS contains no downstream sequence. Intronic and UTR
positions return `None`, meaning no protein prediction was made, not that there
is no biological effect. Coding substitutions assume unchanged splicing.

Uses [NCBI translation table 11, the Bacterial, Archaeal and Plant Plastid Code](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG11)
by default for both SNVs and indels. Complete CDSs are assumed. The first codon
is translated as Met when it is TTG, CTG, ATT, ATC, ATA, ATG, or GTG; internal
codons retain their standard amino acids. A substitution between valid initiation
codons receives `p.Met1=` and `initiator_codon_variant` (LOW impact);
ANN preserves the literal equals sign, giving `p.Met1=`. Other synonymous
substitutions retain repeated amino acids. Loss of a valid initiation
codon receives `p.Met1?` and `start_lost`. This does not predict changes in
initiation efficiency. No per-model GFF `transl_table` override, other genetic
codes, mitochondrial translation, or splice prediction is implemented.
These `*_snv` functions
handle substitutions only; use the variant API below for indels.
The reference allele is checked against the CDS at the variant position; other
sequence and transcript validity is assumed. Results have no protein accession;
callers can prefix the corresponding protein accession if available.

Python API and ANN protein output omit prediction parentheses and use `Ter` for stop.
These are still predicted protein changes. Synonymous
substitutions repeat the amino acid, e.g. `p.Glu2Glu`, as a display preference
instead of the standard HGVS `p.Glu2=` notation.

Run the small coordinate test suite from the repository root:

```sh
python -B -m unittest discover -s python/tests -v
```

Tests cover coordinate examples and mirrored negative-strand transcripts; they
do not yet run differential comparisons against the Java annotation engine.

## Insertions and deletions

The same CLI accepts explicit A/C/G/T insertion, deletion, and replacement
alleles. Shared VCF padding is removed before testing overlap, so an anchor
outside a gene does not hide a deletion inside it. Each ALT is handled separately.

```python
from hgvs_annotate.hgvs import Transcript
from hgvs_annotate.variants import annotate_variant, trim_variant

cds = "ATGGAATGGCCTTAA"
transcript = Transcript("tx", "+", ((0, 15),), 0, 15)
edit = trim_variant(2, "GGAA", "G")  # VCF POS=3; deletes GAA after the anchor
print(annotate_variant(edit, transcript, cds, reference=cds))
# ('tx:c.4_6del', 'p.Glu2del', 'inframe_deletion')
```

`annotate_variant` returns `(dna_hgvs, protein_hgvs, consequence)` and also accepts
trimmed SNVs. Coordinates remain zero-based. `reference`, when supplied, is the
forward-strand chromosome sequence; `cds_sequence` is spliced and oriented to the
transcript. A missing HGVS prediction is `None` (an empty ANN subfield in VCF).

Coding indels wholly within one exon receive `frameshift_variant` when the net
length change is not divisible by three, otherwise `inframe_insertion` or
`inframe_deletion`. Equal-length replacements receive `protein_altering_variant`.
Edits touching the initiating codon receive `start_lost` unless supplied CDS
sequence shows that the altered first codon remains a valid table-11 start.
In that case the usual structural classification applies. These are structural
classifications, not an exhaustive list of all consequences.

With CDS sequence, the altered protein is translated and compared with the
reference to describe deletions, insertions, duplications, replacements, or
frameshifts. Frameshifts use the short form, such as `p.Glu194fs`, identifying
the first changed amino acid without the new residue or stop distance. `p.?` means the
protein change cannot be resolved from the supplied CDS. No downstream UTR
sequence is used to extend translation.

With reference FASTA, pure indels are shifted 3′ **within their containing exon**
and adjacent tandem duplications include the duplicated sequence after `dup`,
in transcript orientation (e.g. katG `c.70_71dupGG` for a genomic CC insertion
on the reverse strand). This applies to API and ANN DNA output; protein
duplications retain their amino-acid notation. Intronic/cross-boundary
normalization and complex replacement normalization are not implemented.
Without FASTA, DNA descriptions use the supplied position after padding removal
and are not guaranteed to be canonical HGVS in repeats.

UTR and intronic indels receive regional terms. Events crossing exon boundaries
receive `transcript_variant` and no protein prediction; events crossing a CDS/UTR
boundary receive `coding_sequence_variant`. Partial deletions crossing a transcript boundary
receive `transcript_variant` with no DNA or protein HGVS; wholly upstream events
are handled as described above. This deliberately avoids
inferring splice outcomes. Symbolic deletion support is described below.

## Whole-transcript deletions

Symbolic `<DEL>` alleles use the VCF `END` field. `POS` is the retained anchor:
deleted bases are `POS + 1` through `END`, inclusive. The equivalent internal
interval is `[POS, END)` in zero-based coordinates. `END` must be greater than
`POS`. An explicit sequence deletion can also produce transcript ablation.

When the deletion contains the entire transcript span (including its UTRs),
the consequence is `transcript_ablation`. Coding models receive SnpEff-style
`p.0?` (predicted absence of protein), even without FASTA. The DNA description
uses the actual deletion endpoints, with strand-aware upstream `c.-` and
downstream `c.*` coordinates that account for spliced UTR lengths.

For `POS=2153726;END=2163016` on `NC_000962.3`, the katG model receives:

```text
ANN=<DEL>|transcript_ablation|HIGH|katG|Rv1908c|transcript|transcript:Rv1908c|protein_coding||c.-6905_*162del|p.0?|||||
```

Every overlapping model is annotated separately, including models entirely
inside the deletion even when both breakpoints lie outside them. Ablated
noncoding transcripts receive the same SO term but no protein prediction;
their DNA annotation is omitted if endpoints lie outside the transcript.

Symbolic deletions that only partially overlap a transcript currently receive
`transcript_variant`, without detailed exon-loss or protein predictions.
Wholly upstream symbolic deletions receive `upstream_gene_variant`. Nominal
`POS`/`END` coordinates are used; `CIPOS`/`CIEND` uncertainty is preserved in the
VCF but is not propagated into HGVS. Apart from mobile-element insertions below, other symbolic SV types and breakends remain
unsupported. No deleted sequence is synthesized or downloaded.

## Mobile-element insertions (custom annotation)

Symbolic `<INS:ME:NAME>` alleles, such as `<INS:ME:IS6110>`, insert a named
element immediately after the retained VCF `POS` base. `END` is not needed or
used to locate the insertion. DNA descriptions use the custom form
`c.194_195_ins[IS6110]`, including the underscore before `ins` and literal brackets.
Element names are retained on either strand; no element sequence is required.

An insertion with both flanking bases inside one coding exon and inside the CDS
receives `transcript_ablation` and `p.0?`. This is a custom disruption rule, not
a prediction based on translating the element. Upstream, UTR, intronic, and
noncoding-exonic insertions retain their regional consequences and no protein
prediction. Exon/transcript boundaries use `transcript_variant`; CDS/UTR
boundaries use `coding_sequence_variant`. Normal upstream selection still applies.

For `NC_000962.3 POS=2263621 ALT=<INS:ME:IS6110>`, the bundled GFF starts
Rv2016 at 2263426, giving:

```text
ANN=<INS:ME:IS6110>|transcript_ablation|HIGH|Rv2016|Rv2016|transcript|transcript:Rv2016|protein_coding|1/1|c.196_197_ins[IS6110]|p.0?|196/576|196/576|66/191||
```

With that GFF, `POS=2263619` would instead give `c.194_195_ins[IS6110]`.
Existing `ANN` is replaced; `END`, genotype, and read-depth fields are preserved.
