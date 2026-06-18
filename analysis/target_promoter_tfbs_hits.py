#!/usr/bin/env python3
"""Summarize motif hits in target promoter FASTA sequences.

This is a local-only TFBS occurrence summary. It does not perform enrichment
against a genomic background.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import re
from pathlib import Path


DEFAULT_REGEX = r"STAT|KLF|SP[0-9]|TEAD|SRF|SMAD|CDX|HAND|PAX|TBX|BRACHYURY|YAP|MEF2|RUNX|FOS|JUN"


def load_promoter_module():
    path = Path(__file__).with_name("promoter_motif_enrichment.py")
    spec = importlib.util.spec_from_file_location("promoter_motif_enrichment", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def gene_from_fasta_name(name: str) -> str:
    return name.split("|")[0]


def family_from_name(name: str) -> str:
    y = name.upper()
    if re.search(r"KLF|SP[0-9]", y):
        return "KLF/SP"
    if "PAX" in y:
        return "PAX"
    if re.search(r"TEAD|YAP", y):
        return "TEAD/YAP"
    if "SMAD" in y:
        return "SMAD"
    if "SRF" in y:
        return "SRF"
    if re.search(r"TBX|TBXT|BRACHYURY", y):
        return "T-box"
    if "CDX" in y:
        return "CDX"
    if "HAND" in y:
        return "HAND"
    if re.search(r"FOS|JUN|AP-1", y):
        return "AP-1"
    if "RUNX" in y:
        return "RUNX"
    if "MEF2" in y:
        return "MEF2"
    if "STAT" in y:
        return "STAT"
    return "Other"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--target-fasta", default="results/promoter_enrichment/target_promoters_1000up_100down_protein_coding.fa")
    parser.add_argument("--motifs", default="resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt")
    parser.add_argument("--outdir", default="results/promoter_enrichment")
    parser.add_argument("--relative-threshold", type=float, default=0.85)
    parser.add_argument("--pseudocount", type=float, default=1e-4)
    parser.add_argument("--motif-regex", default=DEFAULT_REGEX)
    args = parser.parse_args()

    mod = load_promoter_module()
    seqs = mod.parse_fasta(Path(args.target_fasta))
    bg = mod.background_freq(seqs)

    motif_regex = re.compile(args.motif_regex, re.IGNORECASE)
    motifs = [
        m
        for m in mod.parse_meme(Path(args.motifs))
        if motif_regex.search(m["motif_id"]) or motif_regex.search(m["motif_name"])
    ]

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    long_rows = []
    for motif in motifs:
        label = motif["motif_name"] or motif["motif_id"]
        family = family_from_name(label)
        pwm = mod.prepare_pwm(motif["matrix"], bg, args.pseudocount)
        for name, seq in seqs.items():
            gene = gene_from_fasta_name(name)
            score = mod.max_rel_score(seq, pwm)
            hit = score >= args.relative_threshold
            long_rows.append(
                {
                    "gene": gene,
                    "sequence_name": name,
                    "motif_id": motif["motif_id"],
                    "motif_name": label,
                    "family": family,
                    "motif_width": len(motif["matrix"]),
                    "max_relative_score": score,
                    "hit": hit,
                }
            )

    with open(outdir / "target_promoter_tfbs_hits_long.tsv", "w", newline="") as fh:
        fields = ["gene", "sequence_name", "motif_id", "motif_name", "family", "motif_width", "max_relative_score", "hit"]
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(long_rows)

    genes = sorted({r["gene"] for r in long_rows})
    families = sorted({r["family"] for r in long_rows})
    family_gene_rows = []
    for family in families:
        for gene in genes:
            subset = [r for r in long_rows if r["family"] == family and r["gene"] == gene]
            family_gene_rows.append(
                {
                    "family": family,
                    "gene": gene,
                    "hit": any(r["hit"] for r in subset),
                    "max_relative_score": max(r["max_relative_score"] for r in subset),
                    "motif_hits": sum(1 for r in subset if r["hit"]),
                }
            )

    with open(outdir / "target_promoter_tfbs_family_by_gene.tsv", "w", newline="") as fh:
        fields = ["family", "gene", "hit", "max_relative_score", "motif_hits"]
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(family_gene_rows)

    family_rows = []
    for family in families:
        rows = [r for r in family_gene_rows if r["family"] == family]
        family_rows.append(
            {
                "family": family,
                "genes_with_any_hit": sum(1 for r in rows if r["hit"]),
                "genes_total": len(rows),
                "total_motif_hits": sum(r["motif_hits"] for r in rows),
                "mean_max_relative_score": sum(r["max_relative_score"] for r in rows) / len(rows),
            }
        )

    family_rows.sort(key=lambda r: (-r["genes_with_any_hit"], -r["total_motif_hits"], r["family"]))
    with open(outdir / "target_promoter_tfbs_family_summary.tsv", "w", newline="") as fh:
        fields = ["family", "genes_with_any_hit", "genes_total", "total_motif_hits", "mean_max_relative_score"]
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(family_rows)

    motif_rows = []
    for motif_id in sorted({r["motif_id"] for r in long_rows}):
        rows = [r for r in long_rows if r["motif_id"] == motif_id]
        motif_rows.append(
            {
                "motif_id": motif_id,
                "motif_name": rows[0]["motif_name"],
                "family": rows[0]["family"],
                "target_hits": sum(1 for r in rows if r["hit"]),
                "target_total": len(rows),
                "mean_max_relative_score": sum(r["max_relative_score"] for r in rows) / len(rows),
            }
        )
    motif_rows.sort(key=lambda r: (-r["target_hits"], -r["mean_max_relative_score"], r["motif_name"]))
    with open(outdir / "target_promoter_tfbs_motif_summary.tsv", "w", newline="") as fh:
        fields = ["motif_id", "motif_name", "family", "target_hits", "target_total", "mean_max_relative_score"]
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(motif_rows)

    print(f"Scanned {len(motifs)} motifs across {len(seqs)} target promoters.")
    print(f"Wrote TFBS hit summaries to {outdir}")


if __name__ == "__main__":
    main()
