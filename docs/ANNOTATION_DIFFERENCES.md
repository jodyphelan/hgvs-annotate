# Annotation differences and HGVS conventions

The review CSV records these identifiers formed by `D` and four digits in `Difference type ID`.
An ID identifies a documented decision and can be shared by multiple examples.
Keep existing IDs when adding new entries. The comparison marks only the
specific rows covered by a documented decision as `Reviewed`.

## D0001: insertion at a transcript boundary

An insertion receives a transcript annotation only when both reference flanks
lie within the transcript span. Fully upstream insertions remain eligible
under the upstream-window rules.

### Example: PPE48

Variant: `Chromosome:3380439 G>GC`.

The VCF retains the G at position 3380439 and inserts a C between reference
positions 3380439 and 3380440.

SnpEff includes this annotation:

```text
GC|non_coding_transcript_variant|MODIFIER|Rv3022c|Rv3022c|transcript|Rv3022c|pseudogene||||||||
```

SnpEff also reports `splice_region_variant&non_coding_transcript_exon_variant`
with `n.243dupG` for `transcript:Rv3022c`. Both entries describe the insertion
relative to PPE48 and are covered by D0001.

Python intentionally omits both PPE48 (`Rv3022c`) entries. PPE48 spans genomic
positions **3380440–3380682**, inclusive, on the reverse strand. The insertion
is therefore at its annotated 3′ boundary:

| Reference flank | Inside PPE48? |
|---|---|
| 3380439 | No |
| 3380440 | Yes |

### Agreed boundary policy

For VCF output, both reference bases flanking an insertion must lie within the
transcript span for a transcript annotation. An insertion exactly at an outer
transcript boundary is omitted for that model. Fully upstream insertions remain
eligible under the configured upstream-window rules; downstream annotations are
not currently emitted.

This policy applies to explicit sequence insertions and mobile-element
insertions. Internal exon or CDS boundaries retain their existing handling.
The low-level annotation functions may still return a broad `transcript_variant`
when explicitly called with a boundary event; the exclusion occurs during VCF
model selection.

### Why PPE47 is still annotated

PPE47 (`Rv3021c`) spans **3379376–3380452**, inclusive, also on the reverse
strand. Both insertion flanks lie within that model, so Python retains
`non_coding_transcript_exon_variant` with `n.13dupG`.

The inserted genomic C corresponds to G in transcript orientation. Although it
also matches PPE48's terminal G at `n.243`, that sequence equivalence alone does
not establish that the inserted base belongs to the PPE48 transcript.

The missing PPE48 entry is an intentional boundary-policy difference from
SnpEff, not a consequence of leaving unused ANN fields empty. This is a reporting
policy based on annotated coordinates, not a claim that boundary insertions
cannot have biological effects.

## D0002: splice-region annotation at a transcript end without a splice junction

When a variant is near a transcript end and the transcript model has no
annotated splice junction near the variant, omit `splice_region_variant` and
retain the supported consequence. The
[Sequence Ontology definition](https://www.sequenceontology.org/browser/current_release/term/SO%3A0001630/)
ties this term to proximity to a splice site.

### Example: Rv0074

Variant: `Chromosome:83982 A>G`.

| Field | SnpEff | Python |
|---|---|---|
| Consequence | `splice_region_variant&stop_retained_variant` | `stop_retained_variant` |
| DNA HGVS | `c.1235A>G` | `c.1235A>G` |
| Protein HGVS | `p.Ter412Ter` | `p.*412*` |

The bundled H37Rv GFF describes Rv0074 as one continuous forward-strand CDS
at **82748–83983**, inclusive, with no annotated intron. Reference positions
83981–83983 encode **TAA**. The substitution at 83982 changes this to **TGA**,
so the terminal stop codon is retained. The protein descriptions above express
the same outcome, using different stop-symbol formatting.

Python retains `stop_retained_variant` and the separate
`upstream_gene_variant` annotation for Rv0075 with `c.-14A>G`.

### Example: pks3 (Rv1180)

Variant: `Chromosome:1315191 A>C`.

The TBProfiler GFF describes pks3 as a single forward-strand exon and
continuous CDS at **1313725–1315191**, inclusive. The variant changes the last
base of the stop codon. Both tools report `c.1467A>C` and
`p.Ter489Tyrext*?`. SnpEff reports `stop_lost&splice_region_variant`.
Python retains `stop_lost` because the model has no annotated splice junction.

## D0003: in-frame insertion within a codon

Classify an in-frame insertion within an existing codon as
`disruptive_inframe_insertion`, including when the protein change can be
described as a simple insertion.

### Example: PPE13

Variant: `Chromosome:976897 T>TTGG`, the second ALT in the multiallelic
record `T>TTG,TTGG,G`. This decision applies specifically to ALT `TTGG`.

| Field | SnpEff | Python |
|---|---|---|
| Consequence | `conservative_inframe_insertion` | `disruptive_inframe_insertion` |
| DNA HGVS | `c.1306_1307insCCA` | `c.1306_1307insCCA` |
| Protein HGVS | `p.Gln436delinsProLys` | `p.Gln436delinsProLys` |

PPE13 (`Rv0878c`) is on the reverse strand. The genomic insertion of `TGG`
therefore inserts `CCA` in transcript orientation. Codon 436 spans CDS bases
1306–1308, so the insertion is after its first base, within the existing codon.
The bundled reference sequence confirms this change:

```text
Reference:   C       AA  -> CAA       -> Gln
Alternate:   C [CCA] AA  -> CCC | AAA -> Pro | Lys
```

### Agreed classification

Retain Python's `disruptive_inframe_insertion`. Three bases are inserted, so
the downstream reading frame is preserved, but the original Gln codon is
replaced by Pro and Lys codons. Both tools' protein HGVS descriptions agree
with this outcome.

Sequence Ontology defines a
[conservative in-frame insertion](https://sequenceontology.org/browser/current_release/term/SO%3A0001823/)
as occurring between existing codons, and a
[disruptive in-frame insertion](https://sequenceontology.org/browser/current_release/term/SO%3A0001824/)
as occurring within an existing codon. This variant fits the latter.
Here, "disruptive" describes the codon structure, not demonstrated loss of
protein function. No annotation-code change was needed for this case.

### Example: Rv2823c

Variant: `Chromosome:3131469 T>TTGTCGGCGA` in Rv2823c.

| Field | SnpEff | Python |
|---|---|---|
| Consequence | `conservative_inframe_insertion` | `disruptive_inframe_insertion` |
| DNA HGVS | `c.304_305insTCGCCGACA` | `c.304_305insTCGCCGACA` |
| Protein HGVS | `p.Tyr101_Asn102insIleAlaAsp` | `p.Tyr101_Asn102insIleAlaAsp` |

Rv2823c is on the reverse strand. The inserted genomic sequence `TGTCGGCGA`
corresponds to `TCGCCGACA` in transcript orientation. Codon 102 occupies CDS
bases 304–306, so the insertion splits that codon after its first base.
The bundled reference sequence gives:

```text
Reference:  TAC | A             AT | ATC
Alternate:  TAC | A [TCGCCGACA] AT | ATC

Reference codons: TAC | AAT                   | ATC
Alternate codons: TAC | ATC | GCC | GAC | AAT | ATC

Reference protein: Tyr | Asn             | Ile
Alternate protein: Tyr | Ile | Ala | Asp | Asn | Ile
```

### Agreed classification

Retain Python's `disruptive_inframe_insertion`: the nine-base insertion preserves
the reading frame but occurs within an existing codon, consistent with the
[Sequence Ontology definition](https://www.sequenceontology.org/browser/current_release/term/SO%3A0001824/).

The original Asn is reconstructed at the end of the inserted sequence, allowing
the protein change to be described as a simple insertion of Ile–Ala–Asp between
Tyr101 and Asn102. That protein description does not establish that the DNA
insertion occurs between codons. The conservative/disruptive distinction here
describes the DNA-level codon placement, not demonstrated protein dysfunction.

Both tools agree on the DNA and protein HGVS descriptions. No annotation-code
change was needed for this case.

## D0004: frameshifting indel with an immediate stop

When CDS sequence shows that the first changed amino acid is an immediate
stop, report `stop_gained` and use the nonsense form for protein HGVS.

### Example: PE_PGRS25

Variant: `Chromosome:1573380 GC>G`, corresponding to `c.477delG` in
PE_PGRS25 (`Rv1396c`).

| Field | SnpEff | Python |
|---|---|---|
| Consequence | `frameshift_variant` | `stop_gained` |
| DNA HGVS | `c.477delG` | `c.477delG` |
| Protein HGVS | `p.Leu160fs` | `p.Leu160*` |

Deleting CDS base 477 removes the last G of codon 159. The reference sequence
and its altered translation are:

```text
                       Codon 159   Codon 160
Reference:                GGG         CTG       -> Gly–Leu
After deletion:           GGC         TGA       -> Gly–STOP
```

Codon 159 still encodes Gly. The first changed amino acid, Leu160, is immediately
replaced by a stop, with no intervening altered amino-acid sequence.

### Agreed consequence-priority policy

For the tool's single-consequence output, prioritize `stop_gained` when a
frameshifting indel makes the first changed amino acid a stop. The underlying
DNA event is still a frameshift, so SnpEff's `frameshift_variant` label describes
a valid aspect of the event; the consequence difference reflects prioritization.
Python uses this immediate-stop rule when CDS sequence is available. Without
sequence, it retains the structural frameshift classification.

The protein HGVS rule is separate: an immediate stop is described using the
nonsense form, here `p.Leu160*`, rather than a frameshift form. See the
[HGVS frameshift recommendations](https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/).
That notation rule does not itself require choosing `stop_gained` as the sole
Sequence Ontology consequence.

The Python implementation already follows this policy; no additional code
change was needed when documenting this case.

### Example: Rv3655c

Variant: `Chromosome:4095001 CG>C`. Both tools report `c.299delC`. SnpEff
reports `frameshift_variant` and `p.Ser100fs`. Python reports `stop_gained`
and `p.Ser100*` because the first changed amino acid is an immediate stop.
D0004 covers both the consequence and protein HGVS differences.

## D0005: frameshifting replacement with a component missense annotation

Classify the complete replacement by its net length change. For the documented
frameshifting replacement, report `frameshift_variant` alone.

### Example: PE_PGRS55

Variant: `Chromosome:3941727 CAA>AC`, the first ALT in the multiallelic
record `CAA>AC,AA`. This decision applies specifically to ALT `AC` in
PE_PGRS55 (`Rv3511`).

| Field | SnpEff | Python |
|---|---|---|
| Consequence | `frameshift_variant&missense_variant` | `frameshift_variant` |

SnpEff reports `c.2111_2113delCAAinsAC` and `p.Pro704fs`. The complete
replacement removes three bases and inserts two, a net loss of one base that
shifts the reading frame.

SnpEff's `CodonChangeMixed` implementation decomposes this replacement into
the substitution component `CA>AC` and deletion of the final `A`. It annotates
the components separately and combines their effect terms. The substitution
component contributes `missense_variant`, while the deletion contributes
`frameshift_variant`. See
[`CodonChangeMixed.java`](../src/main/java/org/snpeff/interval/codonChange/CodonChangeMixed.java).

### Agreed classification

Retain Python's `frameshift_variant` for the complete allele. The Python tool
classifies the replacement by its net length change rather than combining
effects from separately evaluated components. SnpEff's additional missense
term reflects that decomposition; it does not establish an independent
missense event in addition to the complete frameshifting replacement.

This is an intentional annotation-convention difference, not a missing
consequence in Python. Reproducing SnpEff's exact effect string would require
its component-wise annotation policy. The second ALT, `AA`, is annotated
separately and is outside this decision. No annotation-code change was needed
for this case.

### Example: PE_PGRS56

The same `CAA>AC` allele at `Chromosome:3941727` also affects PE_PGRS56
(`Rv3512`), at `c.4_6`. Both tools report `p.Gln2fs`. The complete allele
has a net loss of one base here as well, so D0005 covers the extra
`missense_variant` in the SnpEff consequence. The DNA HGVS spelling
difference is a separate review item.

## D0006: equivalent protein stop-symbol spelling

Treat `Ter` and `*` as equivalent when they denote the same stop codon and
the rest of the protein description agrees.

### Example: Rv0074

At `Chromosome:83982 A>G`, the previously compared `p.Ter412Ter` and
`p.*412*` both describe a retained stop. The Python formatter now uses
SnpEff's spelling for this case. This ID records the formatting decision
when comparing VCFs that still contain the older Python spelling.

## D0007: downstream flank reported as upstream for a noncoding transcript

Determine upstream from the annotated transcript strand. For a reverse-strand
transcript, the upstream flank lies at higher genomic coordinates. Noncoding
transcript HGVS starts at `n.1`. Flanking variants outside the transcript can
be described in genomic `g.` coordinates.

### Example: Rv2099c

Variant: `Chromosome:2358029 T>TG`.

SnpEff reports `upstream_gene_variant` with `n.-3_-2insG` for Rv2099c.
The TBProfiler GFF places Rv2099c at **2358033–2358206**, inclusive, on
the reverse strand. The insertion falls between 2358029 and 2358030, on
the downstream flank. Python omits the Rv2099c entry under its upstream-only
flank policy.

With the TBProfiler reference FASTA, the forward-strand genomic description
after applying the 3′ rule is `g.2358031dup`. Both tools report
`n.4dupC` for the separate overlapping Rv2098c transcript.

## D0008: HGVS deviation for upstream noncoding coordinates

Retain `upstream_gene_variant` and use negative `n.` offsets on the
transcript strand for all noncoding models, including pseudogenes. Count
`n.-1` from the base immediately upstream of the 5′ transcript boundary.
This rule documents a deliberate deviation from
[standard HGVS numbering](https://hgvs-nomenclature.org/main/background/numbering/),
which uses genomic coordinates for variants outside a noncoding transcript.
Python follows SnpEff's convention where SnpEff emits negative `n.` offsets.
Those matching annotations produce no comparison row.

### Example: glyU

Variant: `Chromosome:386432 C>G`. The reverse-strand tRNA gene `glyU`
(`EBG00000313358`) spans **386204–386274**, so the variant is 158 bases
upstream. Both tools report `upstream_gene_variant`. SnpEff reports
`c.-158G>C`. Python previously reported `g.386432C>G` and now reports
`n.-158G>C`. The current comparison row records the prefix difference and
references D0008 to explain Python's choice of `n.`.

## D0009: deletion-insertion spelling

For DNA replacements, write `<location>delins<inserted sequence>`. The
reference and location identify the deleted bases. Treat SnpEff's
`<location>del<deleted sequence>ins<inserted sequence>` as an equivalent
spelling when the location and inserted sequence agree.
See the [HGVS deletion-insertion recommendation](https://hgvs-nomenclature.org/stable/recommendations/DNA/delins/).

### Example: Rv1179c

Variant: `Chromosome:1313338 A>GC`. The insertion replaces one base 39 bases
upstream of the reverse-strand transcript. Both tools report
`upstream_gene_variant`. SnpEff reports `c.-39delTinsGC`, while Python
reports `c.-39delinsGC`. Both encode the replacement of transcript-strand
`T` with `GC`.

## D0010: protein notation for a synonymous replacement

When translation of the altered CDS predicts an unchanged protein after a
synonymous DNA replacement, Python reports `p.=`. This explicitly records the
unchanged protein sequence when SnpEff supplies only an amino acid position.
Strict HGVS uses `p.(=)` for a prediction; the Python ANN format omits
prediction parentheses.
See the [HGVS protein recommendation](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/).

### Example: PE_PGRS38

Variant: `Chromosome:2423831 ACCGGCGCCG>ACCGGCCCCA`. For PE_PGRS38
(`Rv2162c`), the replacement changes codon 333 from `GGC` to `GGT`
and codon 334 from `GGC` to `GGG`. Both codons still encode glycine.
Both tools report `synonymous_variant`. SnpEff gives `p.335`, while Python
gives `p.=`. D0009 covers the separate DNA spelling difference.

## D0011: tandem duplication upstream of a transcript

When the inserted sequence matches the immediately 5′ reference sequence
in transcript orientation, report a tandem duplication and retain
`upstream_gene_variant`. HGVS gives duplication priority when an extra
copy lies directly 3′ of the original. Python's upstream output uses
extended transcript coordinates and includes the duplicated bases after
`dup`.
See the [HGVS duplication recommendation](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/).

### Example: Rv0108c

Variant: `Chromosome:131174 T>TG`. The insertion adds a `G` between
131174 and 131175. The reference `G` at 131175 is `C` at `c.-71` on
the reverse strand. The inserted `C` lies directly 3′ of that reference
`C` in transcript orientation. SnpEff reports `c.-71_-70insC` and Python
reports `c.-71dupC`. Both report `upstream_gene_variant`.

### Example: Rv1041c and Rv1042c

Variant: `Chromosome:1165521 T>TA`. The insertion adds an `A` immediately
before the reference `A` at 1165522. In the reverse-strand orientation of
both transcripts, the inserted `T` follows that reference `T` directly.
For Rv1041c, SnpEff reports `c.-87_-86insT` and Python reports
`c.-87dupT`. For Rv1042c the corresponding pair is `c.-23_-22insT`
and `c.-23dupT`. Both tools report `upstream_gene_variant` for both
transcripts.

### Examples: Rv1148c and prfB

At `Chromosome:1277869 G>GT`, the inserted `T` duplicates the reference
`T` at 1277870. In the reverse-strand orientation of Rv1148c, this is
`c.-122dupA` (SnpEff: `c.-122_-121insA`).

At `Chromosome:3473996 G>GA`, the inserted `A` duplicates the reference
`A` at 3473997. In the reverse-strand orientation of prfB (`Rv3105c`),
this is `c.-93dupT` (SnpEff: `c.-93_-92insT`). Both tools report
`upstream_gene_variant` in both examples.

## D0012: most C-terminal equivalent placement of a protein indel

Compare the reference and altered protein sequences. When an indel has
multiple equivalent placements, choose the most C-terminal placement under
the protein 3′ rule. Describe an added sequence as a duplication when it
copies the immediately preceding residues in tandem.
See the HGVS recommendations for
[protein deletions](https://hgvs-nomenclature.org/stable/recommendations/protein/deletion/)
and [protein duplications](https://hgvs-nomenclature.org/stable/recommendations/protein/duplication/).

### Example: fhaA

Variant: `Chromosome:24698 GCCGCGTTGCTCGGGGTAA>G`. Both tools report
`c.729_746delTTACCCCGAGCAACGCGG` and `disruptive_inframe_deletion` for
`fhaA` (`Rv0020c`). Deleting residues 244–249 or 246–251 from the reference
produces the same translated protein. SnpEff reports `p.Tyr244_Gly249del`;
Python reports `p.Glu246_Pro251del`, the most C-terminal placement.

### Example: PE_PGRS22

Variant: `Chromosome:1218076 GAACGGCGGC>G` in PE_PGRS22 (`Rv1091`).
Both tools report `c.1611_1619delCGGCGGCAA` and
`disruptive_inframe_deletion`. Removing residues 538–540 or 551–553
produces the same translated protein. SnpEff reports
`p.Gly538_Asn540del`; Python reports `p.Gly551_Gly553del`, the most
C-terminal equivalent placement.

### Examples: PE_PGRS38 and PE_PGRS54

For PE_PGRS38 (`Rv2162c`), ALT `A` at `Chromosome:2423831` deletes
`c.999_1007`. The two placements `p.Gly334_Gly336del` and
`p.Ala344_Gly346del` yield the same altered protein. Python uses the latter.

For PE_PGRS54 (`Rv3508`), ALT `C` at `Chromosome:3932927` deletes
`c.1941_1994`. The two placements `p.Ala648_Gly665del` and
`p.Ala649_Ala666del` yield the same altered protein. Python uses the latter.

### Example: PE_PGRS33

Variant: `Chromosome:2061433 T>TCCGCCGGCG` in PE_PGRS33 (`Rv1818c`).
Both tools report `c.1233_1241dupCGCCGGCGG` and
`disruptive_inframe_insertion`. At the protein level, both descriptions
place an extra Ala–Gly–Gly after Gly414. It matches residues 412–414
immediately before the added copy. SnpEff reports
`p.Gly414_Phe415insAlaGlyGly`; Python reports the tandem duplication
`p.Ala412_Gly414dup`.

### Examples: Rv1004c and Rv1435c

For Rv1004c at `Chromosome:1121663 G>GGGGATGCCGATGCCC`, SnpEff places
the insertion after residue 162. The most C-terminal equivalent placement
is after residue 163, where the added sequence matches residues 159–163.
Python reports `p.Ile159_Gly163dup`.

For Rv1435c at `Chromosome:1612624 T>TATCGGTACCGGTGCGCCAGGG`, SnpEff
places the insertion after residue 109. The most C-terminal equivalent
placement is after residue 118, where the added sequence matches residues
112–118. Python reports `p.Ala112_Gly118dup`.

## D0013: methionine retained at a bacterial initiation codon

When a substitution changes an annotated initiation codon to another valid
start in bacterial translation table 11, retain `initiator_codon_variant`
and report `p.Met1=`. Both codons specify methionine if translation
initiates at that site. This prediction concerns amino acid identity;
initiation efficiency is a separate question.
See the [NCBI bacterial translation table](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG11).

### Example: mmpR5

Variant: `Chromosome:778990 G>T` in `mmpR5` (`Rv0678`). Both tools
report `c.1G>T` and `initiator_codon_variant`. The start changes from
`GTG` to `TTG`. SnpEff reports `p.Val1?`, using the amino acid encoded
by internal `GTG`. Python reports `p.Met1=`, using the initiation
translation for both codons.

## D0014: C-terminal protein extension

When a variant preserves the full reference protein sequence and adds
residues beyond its original C-terminus, describe the protein consequence
as an extension. This includes in-frame additions and frameshifting indels
that allow translation beyond the original stop. Count the original stop
position as 1 and give the position of the next stop when the translated
sequence reaches one. Use `ext*?` when it does not. Retain the applicable
consequence term for the underlying variant.
See the HGVS [insertion](https://hgvs-nomenclature.org/stable/recommendations/protein/insertion/)
and [extension](https://hgvs-nomenclature.org/stable/recommendations/protein/extension/)
recommendations.

### Example: PE_PGRS15

Variant: `Chromosome:968426 A>AGCCGGGTTG` in PE_PGRS15 (`Rv0872c`).
Both tools report `c.1810_1818dupCAACCCGGC` and
`conservative_inframe_insertion`. The altered protein preserves all 606
reference residues and adds Gln–Pro–Gly before terminating at position 610.
SnpEff reports `p.Gly606_Ter607insGlnProGly`. Python reports the extension
as `p.Ter607Glnext*4`, corresponding to strict predicted HGVS
`p.(Ter607GlnextTer4)`.

### Example: Rv1888c

Variant: `Chromosome:2137521 A>ACTCCGATCAC`. Both tools report
`c.558_559insGTGATCGGAG` and `frameshift_variant`. The insertion
preserves the first 186 residues and the original stop position now
encodes Val. SnpEff reports `p.Ter187fs`. Python reports
`p.Ter187Valext*?` because translation within the annotated CDS does
not reach a new stop.
