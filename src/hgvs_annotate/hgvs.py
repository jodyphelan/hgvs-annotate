"""DNA and protein HGVS for SNVs in a supplied transcript.

All genomic coordinates are zero-based; exon and CDS intervals are half-open.
Alleles are supplied on the genomic forward strand. CDS includes the stop codon.
"""

from dataclasses import dataclass
from typing import Literal, Optional


# NCBI table 11 has the same internal assignments as the standard code.
_START_CODONS = frozenset({"TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"})
_CODONS = {
    codon: amino_acid
    for amino_acid, codons in {
        "Phe": "TTT TTC", "Leu": "TTA TTG CTT CTC CTA CTG",
        "Ile": "ATT ATC ATA", "Met": "ATG", "Val": "GTT GTC GTA GTG",
        "Ser": "TCT TCC TCA TCG AGT AGC", "Pro": "CCT CCC CCA CCG",
        "Thr": "ACT ACC ACA ACG", "Ala": "GCT GCC GCA GCG",
        "Tyr": "TAT TAC", "*": "TAA TAG TGA", "His": "CAT CAC",
        "Gln": "CAA CAG", "Asn": "AAT AAC", "Lys": "AAA AAG",
        "Asp": "GAT GAC", "Glu": "GAA GAG", "Cys": "TGT TGC",
        "Trp": "TGG", "Arg": "CGT CGC CGA CGG AGA AGG",
        "Gly": "GGT GGC GGA GGG",
    }.items()
    for codon in codons.split()
}


def _translate_codon(codon: str, first: bool = False) -> str:
    """Use table 11 initiation only at the first codon of a complete CDS."""
    return "Met" if first and codon in _START_CODONS else _CODONS[codon]


def _aa_label(amino_acid: str, position: int) -> str:
    return f"{'Ter' if amino_acid == '*' else amino_acid}{position}"


@dataclass(frozen=True)
class Transcript:
    accession: str
    strand: Literal["+", "-"]
    exons: tuple[tuple[int, int], ...]
    cds_start: Optional[int] = None
    cds_end: Optional[int] = None
    seqid: str = ""
    gene_id: str = ""
    gene_name: str = ""
    feature_id: str = ""
    biotype: str = ""

    @property
    def is_coding(self) -> bool:
        return self.cds_start is not None and self.cds_end is not None

    @property
    def dna_prefix(self) -> str:
        return "c" if self.is_coding else "n"

    def _ordered_exons(self) -> list[tuple[int, int]]:
        return sorted(self.exons, reverse=self.strand == "-")

    def is_upstream(self, pos: int) -> bool:
        """Whether a genomic base lies before the transcript's 5' end."""
        if self.strand == "+":
            return pos < min(start for start, _ in self.exons)
        return pos >= max(end for _, end in self.exons)

    def _offset(self, pos: int) -> int:
        """Return a zero-based offset in the spliced transcript."""
        offset = 0
        for start, end in self._ordered_exons():
            if start <= pos < end:
                return offset + (pos - start if self.strand == "+" else end - 1 - pos)
            offset += end - start
        raise ValueError("Position is not exonic")

    def _exonic_position(self, pos: int) -> str:
        if not self.is_coding:
            return str(self._offset(pos) + 1)
        first = self.cds_start if self.strand == "+" else self.cds_end - 1
        last = self.cds_end - 1 if self.strand == "+" else self.cds_start
        offset = self._offset(pos)
        cds_first, cds_last = self._offset(first), self._offset(last)
        if offset < cds_first:
            return str(offset - cds_first)
        if offset > cds_last:
            return f"*{offset - cds_last}"
        return str(offset - cds_first + 1)

    def position(self, pos: int) -> str:
        """Return a c./n. coordinate, including upstream offsets."""
        exons = self._ordered_exons()
        if self.is_upstream(pos):
            first = exons[0][0] if self.strand == "+" else exons[0][1] - 1
            if not self.is_coding:
                return str(-abs(pos - first))
            cds_first = self.cds_start if self.strand == "+" else self.cds_end - 1
            return str(-(self._offset(cds_first) + abs(pos - first)))
        for start, end in exons:
            if start <= pos < end:
                return self._exonic_position(pos)
        if not min(start for start, _ in exons) <= pos < max(end for _, end in exons):
            if not self.is_coding:
                raise ValueError("Position is outside the transcript")
            last = exons[-1][1] - 1 if self.strand == "+" else exons[-1][0]
            cds_last = self.cds_end - 1 if self.strand == "+" else self.cds_start
            distance = self._offset(last) - self._offset(cds_last) + abs(pos - last)
            return f"*{distance}"

        # Transcript order breaks equal-distance ties toward the preceding exon.
        boundaries = [base for start, end in exons for base in (start, end - 1)]
        anchor = min(boundaries, key=lambda base: abs(base - pos))
        distance = (pos - anchor) * (1 if self.strand == "+" else -1)
        return f"{self._exonic_position(anchor)}{distance:+d}"


def _transcript_alleles(ref: str, alt: str, transcript: Transcript) -> tuple[str, str]:
    ref, alt = ref.upper(), alt.upper()
    if len(ref) != 1 or len(alt) != 1 or ref == alt:
        raise ValueError("Expected a single-base substitution")
    if transcript.strand == "-":
        complement = str.maketrans("ACGT", "TGCA")
        ref, alt = ref.translate(complement), alt.translate(complement)
    return ref, alt


def annotate_snv(pos: int, ref: str, alt: str, transcript: Transcript) -> str:
    """Annotate one SNV; reference matching and transcript validity are assumed."""
    ref, alt = _transcript_alleles(ref, alt, transcript)
    return f"{transcript.accession}:{transcript.dna_prefix}.{transcript.position(pos)}{ref}>{alt}"


def _amino_acid_change(offset: int, ref: str, alt: str, cds_sequence: str) -> tuple[int, str, str]:
    sequence = cds_sequence.upper()
    if sequence[offset] != ref:
        raise ValueError("Reference allele does not match the CDS")
    codon_index, base_index = divmod(offset, 3)
    codon = sequence[codon_index * 3:codon_index * 3 + 3]
    changed = codon[:base_index] + alt + codon[base_index + 1:]
    return codon_index + 1, _translate_codon(codon, codon_index == 0), _translate_codon(changed, codon_index == 0)


def annotate_consequence_snv(
    pos: int, ref: str, alt: str, transcript: Transcript,
    cds_sequence: Optional[str] = None,
) -> str:
    """Return one SO consequence per SNV/transcript; splice effects are not modeled.

    Without CDS sequence, coding variants receive the generic coding_sequence_variant.
    Uses the same complete-CDS and table-11 assumptions as protein HGVS.
    """
    ref, alt = _transcript_alleles(ref, alt, transcript)
    if transcript.is_upstream(pos):
        return "upstream_gene_variant"
    coordinate = transcript.position(pos)
    if not any(start <= pos < end for start, end in transcript.exons):
        return "intron_variant"
    if not transcript.is_coding:
        return "non_coding_transcript_exon_variant"
    if coordinate.startswith("-"):
        return "5_prime_UTR_variant"
    if coordinate.startswith("*"):
        return "3_prime_UTR_variant"
    if cds_sequence is None:
        return "coding_sequence_variant"

    aa_pos, old, new = _amino_acid_change(int(coordinate) - 1, ref, alt, cds_sequence)
    if aa_pos == 1 and old == new == "Met":
        return "initiator_codon_variant"
    if aa_pos == 1 and old == "Met" and new != old:
        return "start_lost"
    if old == "*":
        return "stop_retained_variant" if new == "*" else "stop_lost"
    if new == "*":
        return "stop_gained"
    return "synonymous_variant" if old == new else "missense_variant"


def annotate_protein_snv(
    pos: int, ref: str, alt: str, transcript: Transcript, cds_sequence: str,
) -> Optional[str]:
    """Predict a coding SNV's protein HGVS, or None for intronic/UTR positions.

    Supply the complete spliced CDS (including stop codon), 5' to 3' on the
    transcript strand. Uses NCBI table 11 and assumes normal splicing.
    The result is a p. expression without a protein accession.
    """
    ref, alt = _transcript_alleles(ref, alt, transcript)
    if not transcript.is_coding:
        return None
    coordinate = transcript.position(pos)
    if not coordinate.isdigit():
        return None

    aa_pos, old, new = _amino_acid_change(int(coordinate) - 1, ref, alt, cds_sequence)

    if aa_pos == 1 and old == new == "Met":
        change = "Met1="
    elif aa_pos == 1 and old == "Met" and new != old:
        change = "Met1?"
    elif old == new == "*":
        change = f"{_aa_label(old, aa_pos)}Ter"
    elif old == "*":
        # CDS alone cannot tell us where the extended protein would terminate.
        change = f"{_aa_label(old, aa_pos)}{new}ext*?"
    else:
        change = f"{old}{aa_pos}{new}"
    return f"p.{change}"
