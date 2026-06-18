#!/usr/bin/env python3
"""Extract strand-aware FASTA sequences from BED intervals using a FASTA/FASTA.GZ genome.

This streams the genome one chromosome at a time, so it can use a compressed UCSC
genome FASTA without expanding it to a multi-GB uncompressed file.
"""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path


RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "rt")


def read_bed(path: Path):
    intervals = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            name = fields[3] if len(fields) > 3 else f"{chrom}:{start}-{end}"
            strand = fields[5] if len(fields) > 5 else "+"
            intervals[chrom].append((start, end, name, strand))
    return intervals


def wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def emit_chrom(chrom: str, seq_parts: list[str], intervals, out_fh) -> int:
    if chrom is None or chrom not in intervals:
        return 0
    seq = "".join(seq_parts).upper()
    written = 0
    for start, end, name, strand in intervals[chrom]:
        subseq = seq[start:end]
        if strand == "-":
            subseq = subseq.translate(RC)[::-1]
        out_fh.write(f">{name}|{chrom}:{start}-{end}({strand})\n")
        out_fh.write(wrap(subseq))
        out_fh.write("\n")
        written += 1
    return written


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", required=True, help="Genome FASTA or FASTA.GZ")
    parser.add_argument("--bed", required=True, help="BED intervals")
    parser.add_argument("--out", required=True, help="Output FASTA")
    args = parser.parse_args()

    intervals = read_bed(Path(args.bed))
    total_intervals = sum(len(v) for v in intervals.values())

    current_chrom = None
    seq_parts: list[str] = []
    written = 0
    with open_text(Path(args.genome)) as genome, open(args.out, "w") as out:
        for line in genome:
            line = line.rstrip("\n")
            if line.startswith(">"):
                written += emit_chrom(current_chrom, seq_parts, intervals, out)
                current_chrom = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line.strip())
        written += emit_chrom(current_chrom, seq_parts, intervals, out)

    print(f"Wrote {written} / {total_intervals} intervals to {args.out}")


if __name__ == "__main__":
    main()
