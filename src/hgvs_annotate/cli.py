"""Annotate VCF substitutions and indels with HGVS and SO consequences."""

import argparse
import gzip
import sys
from collections import defaultdict
from contextlib import nullcontext
from pathlib import Path
from typing import Iterable, Optional, TextIO

from .ann import ANN_HEADER, format_ann, impact

from .gff import load_gff, load_sequence_lengths
from .hgvs import Transcript
from .variants import Edit, annotate_deletion, annotate_mobile_insertion, annotate_variant, trim_variant


def load_fasta(path: Path) -> dict[str, str]:
    sequences = defaultdict(list)
    with path.open() as lines:
        for line in lines:
            if line.startswith(">"):
                seqid = line[1:].split()[0]
            elif line.strip():
                sequences[seqid].append(line.strip())
    return {seqid: "".join(parts).upper() for seqid, parts in sequences.items()}


def coding_sequence(transcript: Transcript, genome: dict[str, str]) -> str:
    if not transcript.is_coding:
        raise ValueError("Transcript has no CDS")
    sequence = genome[transcript.seqid]
    cds = "".join(
        sequence[max(start, transcript.cds_start):min(end, transcript.cds_end)]
        for start, end in sorted(transcript.exons)
        if start < transcript.cds_end and end > transcript.cds_start
    )
    if transcript.strand == "-":
        cds = cds.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return cds


def annotate_vcf(
    lines: Iterable[str], output: TextIO, transcripts: dict[str, Transcript],
    genome: Optional[dict[str, str]] = None, upstream_distance: int = 5000,
    circular_lengths: Optional[dict[str, int]] = None,
) -> None:
    """Annotate records; circular_lengths opts selected contigs into upstream wrapping."""
    if upstream_distance < 0:
        raise ValueError("Upstream distance must be non-negative")
    by_chromosome = defaultdict(list)
    cds_cache = {}
    for key, transcript in transcripts.items():
        start = min(start for start, _ in transcript.exons)
        end = max(end for _, end in transcript.exons)
        if transcript.strand == "+":
            start -= upstream_distance
        else:
            end += upstream_distance
        by_chromosome[transcript.seqid].append((key, transcript, start, end))

    for line in lines:
        if line.startswith(("##INFO=<ID=HGVS,", "##INFO=<ID=SO,", "##INFO=<ID=ANN,")):
            continue
        if line.startswith("#"):
            if line.startswith("#CHROM"):
                output.write(ANN_HEADER)
            output.write(line)
            continue
        if not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t")
        chromosome, position, _, ref, alternatives = fields[:5]
        pos = int(position) - 1
        annotations = []
        for alt in alternatives.split(","):
            symbolic_deletion = alt == "<DEL>"
            mobile_element = alt[len("<INS:ME:"):-1] if alt.startswith("<INS:ME:") and alt.endswith(">") else ""
            if symbolic_deletion:
                info_values = dict(value.split("=", 1) for value in fields[7].split(";") if "=" in value)
                # POS is the retained anchor; END is the last deleted base.
                left, right = pos + 1, int(info_values.get("END", "0"))
                if right <= left:
                    raise ValueError("Symbolic <DEL> requires END greater than POS")
            elif mobile_element:
                # POS is the retained base immediately before the insertion.
                left, right = pos, pos + 2
            else:
                if not ref or not alt or set(ref + alt) - set("ACGT") or ref == alt:
                    continue
                edit = trim_variant(pos, ref, alt)
                left, right = edit.span
            for key, transcript, start, end in by_chromosome[chromosome]:
                is_insertion = bool(mobile_element) or (not symbolic_deletion and not edit.ref)
                if is_insertion:
                    tx_start = min(s for s, _ in transcript.exons)
                    tx_end = max(e for _, e in transcript.exons)
                    # Boundary insertions have only one flank in the transcript.
                    # Wholly upstream events still follow the window rules below.
                    if left < tx_start < right or left < tx_end < right:
                        continue
                ann_left, ann_right = left, right
                if left >= end or right <= start:
                    length = (circular_lengths or {}).get(chromosome)
                    if length is None or upstream_distance == 0:
                        continue
                    shift = -length if transcript.strand == "+" else length
                    wrapped_left, wrapped_right = left + shift, right + shift
                    ann_left, ann_right = wrapped_left, wrapped_right
                    if wrapped_left >= end or wrapped_right <= start:
                        continue
                    # Only wrap upstream events, not coding models across the origin.
                    if not (transcript.is_upstream(wrapped_left)
                            and transcript.is_upstream(wrapped_right - 1)):
                        continue
                    if symbolic_deletion:
                        dna, protein, consequence = annotate_deletion(wrapped_left, wrapped_right, transcript)
                    elif mobile_element:
                        dna, protein, consequence = annotate_mobile_insertion(pos + 1 + shift, mobile_element, transcript)
                    else:
                        if genome is not None and genome[chromosome][edit.start:edit.end].upper() != edit.ref:
                            raise ValueError("Reference allele does not match the genome")
                        wrapped_edit = Edit(edit.start + shift, edit.ref, edit.alt)
                        dna, protein, consequence = annotate_variant(wrapped_edit, transcript)
                elif symbolic_deletion:
                    dna, protein, consequence = annotate_deletion(left, right, transcript)
                elif mobile_element:
                    dna, protein, consequence = annotate_mobile_insertion(pos + 1, mobile_element, transcript)
                else:
                    if genome is not None and transcript.is_coding:
                        if key not in cds_cache:
                            cds_cache[key] = coding_sequence(transcript, genome)
                    dna, protein, consequence = annotate_variant(
                        edit, transcript, cds_cache.get(key),
                        genome[chromosome] if genome is not None else None,
                    )
                annotations.append((impact(consequence), format_ann(
                    alt, transcript, dna, protein, consequence, ann_left, ann_right,
                    is_insertion=is_insertion,
                )))
        info = [value for value in fields[7].split(";") if value != "." and not value.startswith(("HGVS=", "SO=", "ANN="))]
        if annotations:
            priorities = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
            annotations.sort(key=lambda annotation: priorities[annotation[0]])
            info.append("ANN=" + ",".join(annotation for _, annotation in annotations))
        fields[7] = ";".join(info) or "."
        output.write("\t".join(fields) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path,
                        help="Input VCF or .vcf.gz file (default: stdin)")
    parser.add_argument("--vcf", type=Path, help="Alternative to the positional input path")
    parser.add_argument("--gff", required=True, type=Path, help="GFF3 annotation file")
    parser.add_argument("--fasta", required=True, type=Path, help="Reference genome FASTA")
    parser.add_argument("--upstream", type=int, default=5000, metavar="BASES", help="Upstream window (default: 5000; 0 disables)")
    parser.add_argument("--linear", action="store_true", help="Disable circular upstream annotation (default: circular where sequence length is known)")
    args = parser.parse_args()
    if args.input is not None and args.vcf is not None:
        parser.error("specify the VCF either as a positional path or with --vcf")
    if not args.gff.is_file():
        parser.error("GFF file not found; supply --gff with the path to your annotation file")
    if not args.fasta.is_file():
        parser.error("Reference genome FASTA not found; supply --fasta with the path to your FASTA file")
    transcripts = load_gff(args.gff)
    genome = load_fasta(args.fasta)
    circular_lengths = {} if args.linear else load_sequence_lengths(args.gff)
    if not args.linear:
        circular_lengths.update({seqid: len(sequence) for seqid, sequence in genome.items()})
    vcf_path = args.input or args.vcf
    if vcf_path is None or vcf_path == Path("-"):
        source = nullcontext(sys.stdin)
    elif vcf_path.suffix == ".gz":
        source = gzip.open(vcf_path, "rt", encoding="utf-8")
    else:
        source = vcf_path.open(encoding="utf-8")
    with source as lines:
        annotate_vcf(lines, sys.stdout, transcripts, genome, args.upstream, circular_lengths)


if __name__ == "__main__":
    main()

