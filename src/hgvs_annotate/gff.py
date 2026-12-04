"""Load coding/noncoding transcripts and gene-linked CDS models from GFF3."""

from collections import defaultdict
from pathlib import Path
from typing import Iterable, Union
from urllib.parse import unquote

from .hgvs import Transcript


def parse_gff(lines: Iterable[str]) -> dict[str, Transcript]:
    """Return transcripts keyed by GFF3 ID, independent of feature order.

    Uses explicit exons, or CDS intervals for gene parents without exons.
    CDS includes the stop codon. Internal CDS phases describe split codons;
    they must not be subtracted from exon lengths or CDS coordinates.
    """
    exons = defaultdict(list)
    coding = defaultdict(list)
    locations = {}
    accessions = {}
    genes = set()
    gene_attributes = {}
    transcript_attributes = {}

    for line in lines:
        if line.strip() == "##FASTA":
            break
        if not line.strip() or line.startswith("#"):
            continue
        seqid, source, feature, start, end, score, strand, phase, attributes = line.rstrip("\r\n").split("\t")
        is_gene = feature == "gene" or feature.endswith("_gene")
        is_transcript = feature.endswith("RNA") or feature in {"transcript", "pseudogenic_transcript"}
        if feature not in {"exon", "CDS", "pseudogene"} and not is_gene and not is_transcript:
            continue
        attrs = dict(item.split("=", 1) for item in attributes.split(";") if item and item != ".")
        if feature == "pseudogene":
            # ENA uses the same feature type for the gene and its transcript.
            is_transcript = "Parent" in attrs
            is_gene = not is_transcript
        if is_gene:
            gene_id = unquote(attrs["ID"])
            genes.add(gene_id)
            gene_attributes[gene_id] = {key: unquote(value) for key, value in attrs.items()}
            continue
        if is_transcript:
            transcript_id = unquote(attrs["ID"])
            accessions[transcript_id] = unquote(attrs.get("transcript_id", attrs["ID"]))
            transcript_attributes[transcript_id] = {key: unquote(value) for key, value in attrs.items()}
            # A transcript belongs to its first gene parent; split before decoding.
            transcript_attributes[transcript_id]["Parent"] = unquote(attrs.get("Parent", "").split(",")[0])
            continue

        interval = (int(start) - 1, int(end))
        # Split first: an escaped comma can itself be part of a parent ID.
        for parent in attrs["Parent"].split(","):
            transcript_id = unquote(parent)
            locations[transcript_id] = (unquote(seqid), strand)
            if feature == "exon":
                exons[transcript_id].append(interval)
            else:
                coding[transcript_id].append(interval)

    transcripts = {}
    for transcript_id in dict.fromkeys((*coding, *exons)):
        cds = coding.get(transcript_id, [])
        intervals = exons.get(transcript_id)
        if intervals is None and transcript_id in genes:
            intervals = cds
        if intervals is None:
            continue
        seqid, strand = locations[transcript_id]
        metadata = transcript_attributes.get(transcript_id, {})
        parent = transcript_id if transcript_id in genes else metadata.get("Parent", "")
        gene = gene_attributes.get(parent, {})
        gene_id = gene.get("locus_tag", gene.get("gene_id", parent))
        if gene_id.startswith("gene-"):
            gene_id = gene_id[5:]
        gene_name = gene.get("gene", gene.get("Name", gene_id))
        feature_id = "transcript:" + gene_id if transcript_id in genes else accessions.get(transcript_id, transcript_id)
        transcripts[transcript_id] = Transcript(
            accession=accessions.get(transcript_id, transcript_id),
            strand=strand,
            exons=tuple(sorted(set(intervals))),
            cds_start=min((start for start, _ in cds), default=None),
            cds_end=max((end for _, end in cds), default=None),
            seqid=seqid,
            gene_id=gene_id,
            gene_name=gene_name,
            feature_id=feature_id,
            biotype=metadata.get("transcript_biotype", metadata.get("biotype", gene.get("gene_biotype", "protein_coding" if cds else "non_coding"))),
        )
    return transcripts


def load_gff(path: Union[str, Path]) -> dict[str, Transcript]:
    """Read a plain-text GFF3 file; embedded FASTA is not loaded."""
    with Path(path).open(encoding="utf-8") as lines:
        return parse_gff(lines)


def load_sequence_lengths(path: Union[str, Path]) -> dict[str, int]:
    """Read full sequence lengths from GFF3 sequence-region directives."""
    lengths = {}
    with Path(path).open(encoding="utf-8") as lines:
        for line in lines:
            if line.strip() == "##FASTA":
                break
            if line.startswith("##sequence-region "):
                _, seqid, start, end = line.split()
                if int(start) == 1:
                    lengths[unquote(seqid)] = int(end)
    return lengths
