"""Serialize predictions using SnpEff's sixteen-field ANN layout."""

from typing import Optional
from urllib.parse import quote

from .hgvs import Transcript


ANN_HEADER = '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: \'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type | Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p | cDNA.pos / cDNA.length | CDS.pos / CDS.length | AA.pos / AA.length | Distance | ERRORS / WARNINGS / INFO\'">\n'


def impact(consequence: str) -> str:
    if consequence in {"transcript_ablation", "frameshift_variant", "stop_gained", "stop_lost", "start_lost"}:
        return "HIGH"
    if consequence in {"missense_variant", "conservative_inframe_insertion", "disruptive_inframe_insertion",
                       "conservative_inframe_deletion", "disruptive_inframe_deletion", "protein_altering_variant"}:
        return "MODERATE"
    if consequence in {"synonymous_variant", "stop_retained_variant", "initiator_codon_variant"}:
        return "LOW"
    return "MODIFIER"


def format_ann(
    allele: str, transcript: Transcript, dna: Optional[str], protein: Optional[str],
    consequence: str, left: int, right: int, is_insertion: bool = False,
) -> str:
    """Populate seven fields while retaining all sixteen ANN slots.

    Coordinate arguments are retained for existing callers but are not serialized.
    """
    values = [""] * 16
    values[0] = allele
    values[1] = consequence
    values[3] = transcript.gene_name or transcript.gene_id or transcript.accession
    values[4] = transcript.gene_id or transcript.accession
    values[6] = transcript.feature_id or transcript.accession
    # Feature_ID identifies the transcript used in the DNA description.
    values[9] = dna.removeprefix(f"{transcript.accession}:") if dna is not None else ""
    values[10] = protein or ""
    return "|".join(
        quote(value, safe=":().<>*?+-_[]/" + ("=" if index == 10 else ""))
        for index, value in enumerate(values)
    )
