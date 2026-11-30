"""Serialize predictions using SnpEff's sixteen-field ANN layout."""

from typing import Optional
from urllib.parse import quote

from .hgvs import Transcript


ANN_HEADER = '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: \'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type | Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p | cDNA.pos / cDNA.length | CDS.pos / CDS.length | AA.pos / AA.length | Distance | ERRORS / WARNINGS / INFO\'">\n'


def impact(consequence: str) -> str:
    if consequence in {"transcript_ablation", "frameshift_variant", "stop_gained", "stop_lost", "start_lost"}:
        return "HIGH"
    if consequence in {"missense_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant"}:
        return "MODERATE"
    if consequence in {"synonymous_variant", "stop_retained_variant", "initiator_codon_variant"}:
        return "LOW"
    return "MODIFIER"


def format_ann(
    allele: str, transcript: Transcript, dna: Optional[str], protein: Optional[str],
    consequence: str, left: int, right: int,
) -> str:
    """Use transcript-oriented first affected base for positions and rank.

    left/right describe the actual edit span (both flanks for insertions),
    shifted into the upstream interval for circular annotations. Position fields
    are omitted for events crossing exon/CDS boundaries or spanning a transcript.
    """
    rank = cdna = cds = aa = distance = ""
    exons = transcript._ordered_exons()
    if consequence == "upstream_gene_variant":
        distance = str(exons[0][0] - (right - 1) if transcript.strand == "+" else left - exons[0][1] + 1)
    elif not (left <= min(s for s, _ in exons) and right >= max(e for _, e in exons)):
        for index, (start, end) in enumerate(exons, 1):
            if start <= left and right <= end:
                rank = f"{index}/{len(exons)}"
                pos = left if transcript.strand == "+" else right - 1
                cdna = f"{transcript._offset(pos) + 1}/{sum(e - s for s, e in exons)}"
                if transcript.is_coding and transcript.cds_start <= left and right <= transcript.cds_end:
                    coordinate = int(transcript.position(pos))
                    length = sum(max(0, min(e, transcript.cds_end) - max(s, transcript.cds_start)) for s, e in exons)
                    cds = f"{coordinate}/{length}"
                    aa = f"{(coordinate - 1) // 3 + 1}/{max(0, length // 3 - 1)}"
                break
        if consequence == "intron_variant":
            for index, (first, second) in enumerate(zip(exons, exons[1:]), 1):
                low, high = sorted((first, second))
                if low[1] <= left and right <= high[0]:
                    rank = f"{index}/{len(exons) - 1}"
                    break
    # ANN has a dedicated Feature_ID: the DNA field contains only c./n. HGVS.
    dna_value = dna[len(transcript.accession) + 1:] if dna is not None else ""
    protein_value = protein or ""
    values = [allele, consequence, impact(consequence), transcript.gene_name or transcript.gene_id or transcript.accession,
              transcript.gene_id or transcript.accession, "transcript", transcript.feature_id or transcript.accession,
              transcript.biotype or ("protein_coding" if transcript.is_coding else "non_coding"),
              rank, dna_value, protein_value, cdna, cds, aa, distance, ""]
    return "|".join(
        quote(value, safe=":().<>*?+-_[]/" + ("=" if index == 10 else ""))
        for index, value in enumerate(values)
    )
