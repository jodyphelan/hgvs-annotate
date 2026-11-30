"""Small-variant annotation, including VCF-anchored insertions and deletions."""

from dataclasses import dataclass
from typing import Optional

from .hgvs import (
    Transcript, _START_CODONS, _translate_codon,
    annotate_consequence_snv, annotate_protein_snv, annotate_snv,
)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


@dataclass(frozen=True)
class Edit:
    start: int
    ref: str
    alt: str

    @property
    def end(self) -> int:
        return self.start + len(self.ref)

    @property
    def span(self) -> tuple[int, int]:
        # Insertions need the bases on both sides of the insertion point.
        return (self.start, self.end) if self.ref else (self.start - 1, self.start + 1)


def trim_variant(pos: int, ref: str, alt: str) -> Edit:
    """Remove shared VCF padding; retain forward-strand genomic coordinates."""
    ref, alt = ref.upper(), alt.upper()
    while ref and alt and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return Edit(pos, ref, alt)


def _range(transcript: Transcript, start: int, end: int) -> str:
    first, last = (start, end - 1) if transcript.strand == "+" else (end - 1, start)
    left, right = transcript.position(first), transcript.position(last)
    return left if first == last else f"{left}_{right}"


def annotate_deletion(
    start: int, end: int, transcript: Transcript,
) -> tuple[Optional[str], Optional[str], str]:
    """Annotate a symbolic deletion's zero-based, half-open interval.

    Full coverage is transcript ablation; partial overlaps receive a broader
    consequence. No reference sequence or translation is needed.
    """
    tx_start = min(s for s, _ in transcript.exons)
    tx_end = max(e for _, e in transcript.exons)
    dna = None
    if transcript.is_coding or (tx_start <= start and end <= tx_end):
        dna = f"{transcript.accession}:{transcript.dna_prefix}.{_range(transcript, start, end)}del"
    if start <= tx_start and end >= tx_end:
        return dna, "p.0?" if transcript.is_coding else None, "transcript_ablation"
    if transcript.is_upstream(start) and transcript.is_upstream(end - 1):
        return dna, None, "upstream_gene_variant"
    return dna, None, "transcript_variant"


def _shift(edit: Edit, transcript: Transcript, reference: str) -> Edit:
    """Apply the 3' rule to pure indels within a single exon."""
    if edit.ref and edit.alt:
        return edit
    left, right = edit.span
    exon = next(((s, e) for s, e in transcript.exons if s <= left and right <= e), None)
    if exon is None:
        return edit
    low, high = exon
    start, motif = edit.start, edit.ref or edit.alt
    if transcript.strand == "+":
        # Leave both insertion flanks inside the exon.
        limit = high if edit.ref else high - 1
        while start + len(edit.ref) < limit and reference[start + len(edit.ref)] == motif[0]:
            start, motif = start + 1, motif[1:] + motif[0]
    else:
        limit = low if edit.ref else low + 1
        while start > limit and reference[start - 1] == motif[-1]:
            start, motif = start - 1, motif[-1] + motif[:-1]
    return Edit(start, motif if edit.ref else "", motif if edit.alt else "")


def annotate_mobile_insertion(
    start: int, element: str, transcript: Transcript,
) -> tuple[Optional[str], Optional[str], str]:
    """Annotate an element inserted before zero-based start, without its sequence.

    Coding-exon insertions use the custom transcript-ablation convention.
    Element names are labels and are never reverse-complemented or translated.
    """
    left, right = start - 1, start + 1
    tx_start = min(s for s, _ in transcript.exons)
    tx_end = max(e for _, e in transcript.exons)
    upstream = transcript.is_upstream(left) and transcript.is_upstream(right - 1)
    if upstream and not transcript.is_coding:
        return None, None, "upstream_gene_variant"
    if (left < tx_start or right > tx_end) and not upstream:
        return None, None, "transcript_variant"
    dna = f"{transcript.accession}:{transcript.dna_prefix}.{_range(transcript, left, right)}_ins[{element}]"
    if upstream:
        return dna, None, "upstream_gene_variant"
    if not any(s <= left and right <= e for s, e in transcript.exons):
        overlaps_exon = any(s < right and left < e for s, e in transcript.exons)
        return dna, None, "transcript_variant" if overlaps_exon else "intron_variant"
    if not transcript.is_coding:
        return dna, None, "non_coding_transcript_exon_variant"
    coordinates = [transcript.position(left), transcript.position(right - 1)]
    if all(c.startswith("-") for c in coordinates):
        return dna, None, "5_prime_UTR_variant"
    if all(c.startswith("*") for c in coordinates):
        return dna, None, "3_prime_UTR_variant"
    if all(c.isdigit() for c in coordinates):
        return dna, "p.0?", "transcript_ablation"
    return dna, None, "coding_sequence_variant"


def _translate(sequence: str) -> list[str]:
    protein = []
    for offset in range(0, len(sequence) - 2, 3):
        amino_acid = _translate_codon(sequence[offset:offset + 3], offset == 0)
        protein.append(amino_acid)
        if amino_acid == "Ter":
            break
    return protein


def _protein_edit(cds: str, start: int, end: int, inserted: str) -> str:
    altered = cds[:start] + inserted + cds[end:]
    if start < 3 and altered[:3] not in _START_CODONS:
        return "p.Met1?"
    old, new = _translate(cds), _translate(altered)
    first = 0
    while first < min(len(old), len(new)) and old[first] == new[first]:
        first += 1
    if old == new:
        return "p.="
    if first == len(old) or first == len(new):
        return "p.?"
    label = f"{old[first]}{first + 1}"
    if new[first] == "Ter":
        return f"p.{label}Ter"
    if old[first] == "Ter":
        distance = str(new.index("Ter") - first + 1) if "Ter" in new else "?"
        return f"p.{label}{new[first]}extTer{distance}"
    if (len(inserted) - (end - start)) % 3:
        return f"p.{label}fs"
    if not new or new[-1] != "Ter":
        return "p.?"

    old_end, new_end = len(old), len(new)
    while old_end > first and new_end > first and old[old_end - 1] == new[new_end - 1]:
        old_end, new_end = old_end - 1, new_end - 1
    added = "".join(new[first:new_end])

    def aa_range(left: int, right: int) -> str:
        a, b = f"{old[left]}{left + 1}", f"{old[right - 1]}{right}"
        return a if right - left == 1 else f"{a}_{b}"

    if old_end == first:
        count = new_end - first
        if first >= count and old[first - count:first] == new[first:new_end]:
            return f"p.{aa_range(first - count, first)}dup"
        return f"p.{old[first - 1]}{first}_{old[first]}{first + 1}ins{added}"
    location = aa_range(first, old_end)
    if not added:
        return f"p.{location}del"
    if old_end - first == 1 and new_end - first == 1:
        return f"p.{location}{added}"
    return f"p.{location}delins{added}"


def annotate_variant(
    edit: Edit, transcript: Transcript, cds_sequence: Optional[str] = None,
    reference: Optional[str] = None,
) -> tuple[Optional[str], Optional[str], str]:
    """Return DNA HGVS, protein HGVS, and one SO term for an overlapping edit.

    Reference is the forward-strand chromosome sequence. Detailed coding indel
    predictions require an edit wholly inside one coding exon. Other events
    receive regional consequences; unsupported HGVS is returned as None.
    """
    if not edit.ref and not edit.alt:
        raise ValueError("Variant has no sequence change")
    if reference is not None:
        reference = reference.upper()
        if reference[edit.start:edit.end] != edit.ref:
            raise ValueError("Reference allele does not match the genome")
    left, right = edit.span
    if edit.ref and not edit.alt:
        tx_start = min(s for s, _ in transcript.exons)
        tx_end = max(e for _, e in transcript.exons)
        if left <= tx_start and right >= tx_end:
            return annotate_deletion(left, right, transcript)
    if not transcript.is_coding and transcript.is_upstream(left) and transcript.is_upstream(right - 1):
        return None, None, "upstream_gene_variant"
    if len(edit.ref) == len(edit.alt) == 1:
        return (
            annotate_snv(edit.start, edit.ref, edit.alt, transcript),
            annotate_protein_snv(edit.start, edit.ref, edit.alt, transcript, cds_sequence) if cds_sequence is not None else None,
            annotate_consequence_snv(edit.start, edit.ref, edit.alt, transcript, cds_sequence),
        )
    if reference is not None:
        edit = _shift(edit, transcript, reference)
    left, right = edit.span
    tx_start = min(s for s, _ in transcript.exons)
    tx_end = max(e for _, e in transcript.exons)
    upstream = transcript.is_upstream(left) and transcript.is_upstream(right - 1)
    if (left < tx_start or right > tx_end) and not upstream:
        return None, None, "transcript_variant"

    alt = edit.alt if transcript.strand == "+" else reverse_complement(edit.alt)
    location = _range(transcript, left, right)
    change = f"{location}delins{alt}" if edit.ref and alt else f"{location}del" if edit.ref else f"{location}ins{alt}"
    if not edit.ref and reference is not None:
        dup_start = edit.start - len(edit.alt) if transcript.strand == "+" else edit.start
        dup_end = dup_start + len(edit.alt)
        if any(s <= dup_start and dup_end <= e for s, e in transcript.exons) and reference[dup_start:dup_end] == edit.alt:
            change = f"{_range(transcript, dup_start, dup_end)}dup{alt}"
    dna = f"{transcript.accession}:{transcript.dna_prefix}.{change}"
    if upstream:
        return dna, None, "upstream_gene_variant"
    exon = next(((s, e) for s, e in transcript.exons if s <= left and right <= e), None)
    if exon is None:
        overlaps_exon = any(s < right and left < e for s, e in transcript.exons)
        return dna, None, "transcript_variant" if overlaps_exon else "intron_variant"
    if not transcript.is_coding:
        return dna, None, "non_coding_transcript_exon_variant"
    coordinates = [transcript.position(left), transcript.position(right - 1)]
    if all(c.startswith("-") for c in coordinates):
        return dna, None, "5_prime_UTR_variant"
    if all(c.startswith("*") for c in coordinates):
        return dna, None, "3_prime_UTR_variant"
    if not all(c.isdigit() for c in coordinates):
        return dna, None, "coding_sequence_variant"

    positions = sorted(int(c) - 1 for c in coordinates)
    start, end = (positions[0], positions[1] + 1) if edit.ref else (positions[1], positions[1])
    delta = len(edit.alt) - len(edit.ref)
    cds = cds_sequence.upper() if cds_sequence is not None else None
    altered = None if cds is None else cds[:start] + alt + cds[end:]
    if start < 3 and (altered is None or altered[:3] not in _START_CODONS):
        consequence = "start_lost"
    elif delta % 3:
        consequence = "frameshift_variant"
    elif delta > 0:
        consequence = "inframe_insertion"
    elif delta < 0:
        consequence = "inframe_deletion"
    else:
        consequence = "protein_altering_variant"
    protein = None
    if cds_sequence is not None:
        cds = cds_sequence.upper()
        ref = edit.ref if transcript.strand == "+" else reverse_complement(edit.ref)
        if cds[start:end] != ref:
            raise ValueError("Reference allele does not match the CDS")
        protein = _protein_edit(cds, start, end, alt)
    return dna, protein, consequence
