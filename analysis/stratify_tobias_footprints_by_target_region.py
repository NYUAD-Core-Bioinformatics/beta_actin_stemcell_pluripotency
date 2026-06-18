#!/usr/bin/env python3
"""Summarize TOBIAS motif-instance scores within target-linked regions."""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


FAMILY_ORDER = [
    "AP-1",
    "KLF/SP",
    "TEAD/YAP",
    "STAT",
    "T-box",
    "PAX",
    "MEF2",
    "CDX",
    "RUNX",
    "SMAD",
    "HAND",
    "SRF",
]

REGION_LABELS = {
    "promoter": "Target promoters",
    "tss20kb_nonpromoter": "TSS +/-20 kb non-promoter peaks",
    "tss20kb_distal_only": "TSS +/-20 kb distal peaks only",
    "tss20kb_all": "TSS +/-20 kb all linked peaks",
}

LOG2FC_COLS = ["WT_KO_log2fc", "WT_NLS_log2fc", "KO_NLS_log2fc"]
OVERVIEW_COLS = ["additional_1", *LOG2FC_COLS]


def safe_float(value: object) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def read_manifest(path: Path) -> dict[str, str]:
    with path.open() as handle:
        return {row["motif_id"]: row["family"] for row in csv.DictReader(handle, delimiter="\t")}


def add_link(mapping: dict[str, dict[str, set[str]]], region: str, peak_id: str, gene: str) -> None:
    if not peak_id or not gene:
        return
    mapping[region].setdefault(peak_id, set()).add(gene)


def read_region_peak_gene_links(promoter_links: Path, tss20kb_links: Path) -> dict[str, dict[str, set[str]]]:
    mapping: dict[str, dict[str, set[str]]] = defaultdict(dict)

    with promoter_links.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            add_link(mapping, "promoter", row.get("peak_id", ""), row.get("gene", ""))

    with tss20kb_links.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            peak_id = row.get("peak_id", "")
            gene = row.get("gene", "")
            link_class = row.get("link_class", "")
            add_link(mapping, "tss20kb_all", peak_id, gene)
            if link_class != "promoter":
                add_link(mapping, "tss20kb_nonpromoter", peak_id, gene)
            if link_class == "distal_tss20kb":
                add_link(mapping, "tss20kb_distal_only", peak_id, gene)

    return dict(mapping)


def read_target_genes(promoter_links: Path) -> list[str]:
    genes: list[str] = []
    seen: set[str] = set()
    with promoter_links.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            gene = row.get("gene", "")
            if gene and gene not in seen:
                genes.append(gene)
                seen.add(gene)
    return genes


def overview_files(bindetect_dir: Path) -> list[Path]:
    return sorted(bindetect_dir.glob("_*/*_overview.txt"))


def motif_id_from_overview(path: Path) -> str:
    return path.parent.name.lstrip("_")


def summarize_motif_region(
    motif_id: str,
    family: str,
    overview: pd.DataFrame,
    region: str,
    peak_to_genes: dict[str, set[str]],
) -> tuple[dict[str, object] | None, dict[str, dict[str, int]]]:
    peak_ids = set(peak_to_genes)
    selected = overview[overview["additional_1"].isin(peak_ids)].copy()
    if selected.empty:
        return None, {}

    selected_peaks = set(selected["additional_1"].astype(str))
    target_genes: set[str] = set()
    gene_counts: dict[str, dict[str, int]] = defaultdict(lambda: {"n_sites": 0, "n_peaks": 0})
    for peak_id, peak_group in selected.groupby("additional_1", sort=False):
        genes = peak_to_genes.get(str(peak_id), set())
        for gene in genes:
            target_genes.add(gene)
            gene_counts[gene]["n_sites"] += len(peak_group)
            gene_counts[gene]["n_peaks"] += 1

    row: dict[str, object] = {
        "region": region,
        "region_label": REGION_LABELS[region],
        "motif_id": motif_id,
        "family": family,
        "n_sites": len(selected),
        "n_peaks": len(selected_peaks),
        "n_target_genes": len(target_genes),
    }
    for col in LOG2FC_COLS:
        row[f"median_{col}"] = float(selected[col].astype(float).median())
        row[f"mean_{col}"] = float(selected[col].astype(float).mean())
    return row, gene_counts


def order_key(row: dict[str, object]) -> tuple[int, str, str]:
    family = str(row.get("family", ""))
    family_i = FAMILY_ORDER.index(family) if family in FAMILY_ORDER else len(FAMILY_ORDER)
    return family_i, str(row.get("region", "")), str(row.get("motif_id", ""))


def summarize_family_rows(
    motif_rows: list[dict[str, object]],
    family_gene_counts: dict[tuple[str, str, str], dict[str, int]],
    target_genes: list[str],
) -> list[dict[str, object]]:
    motif_by_region_family: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    for row in motif_rows:
        motif_by_region_family[(str(row["region"]), str(row["family"]))].append(row)

    regions = ["promoter", "tss20kb_nonpromoter", "tss20kb_distal_only", "tss20kb_all"]
    rows: list[dict[str, object]] = []
    for region in regions:
        for family in FAMILY_ORDER:
            group = motif_by_region_family.get((region, family), [])
            gene_hits = {
                gene
                for gene in target_genes
                if family_gene_counts.get((region, family, gene), {}).get("n_sites", 0) > 0
            }
            row: dict[str, object] = {
                "region": region,
                "region_label": REGION_LABELS[region],
                "family": family,
                "n_motifs_with_sites": len(group),
                "n_sites": sum(int(x["n_sites"]) for x in group),
                "n_peaks_motif_summed": sum(int(x["n_peaks"]) for x in group),
                "target_genes_with_hit": len(gene_hits),
                "target_genes_total": len(target_genes),
            }
            for col in LOG2FC_COLS:
                values = [safe_float(x[f"median_{col}"]) for x in group if not math.isnan(safe_float(x[f"median_{col}"]))]
                row[f"median_motif_{col}"] = float(np.median(values)) if values else math.nan
                row[f"mean_motif_{col}"] = float(np.mean(values)) if values else math.nan
            rows.append(row)
    return rows


def write_table(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_readme(outdir: Path) -> None:
    text = """# Regional target-linked TOBIAS motif-instance summaries

This folder stratifies existing TOBIAS/BINDetect motif-instance overview files by target-linked ATAC peak class.

Regions:

- `promoter`: consensus peaks overlapping the 18 target-gene promoter windows.
- `tss20kb_nonpromoter`: target-linked TSS +/-20 kb peaks excluding promoter-overlapping peaks; this includes intragenic/gene-body and local distal peaks.
- `tss20kb_distal_only`: target-linked TSS +/-20 kb peaks outside both promoter and gene body annotations.
- `tss20kb_all`: all target-linked TSS +/-20 kb peaks.

The reported footprint direction is the median motif-level site log2 footprint-score ratio from TOBIAS overview files, summarized within each region. Positive WT/KO or WT/NLS values indicate higher regional footprint score in WT than in the perturbation. These regional summaries are descriptive and region-restricted; they do not replace the global BINDetect motif-level statistical tests.
"""
    (outdir / "README.md").write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bindetect-dir",
        default="results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/bindetect_candidate_hocomoco_compat",
    )
    parser.add_argument("--manifest", default="resources/H14CORE_candidate_mechanism_motifs.tsv")
    parser.add_argument("--promoter-links", default="results/atac_reanalysis/target_promoter_peak_DA.tsv")
    parser.add_argument("--tss20kb-links", default="results/target_regulatory_neighborhood_20kb/target_tss20kb_peak_links.tsv")
    parser.add_argument(
        "--outdir",
        default="results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/regional_target_summaries",
    )
    args = parser.parse_args()

    bindetect_dir = Path(args.bindetect_dir)
    outdir = Path(args.outdir)
    motif_to_family = read_manifest(Path(args.manifest))
    region_peak_gene_links = read_region_peak_gene_links(Path(args.promoter_links), Path(args.tss20kb_links))
    target_genes = read_target_genes(Path(args.promoter_links))

    motif_rows: list[dict[str, object]] = []
    family_gene_counts: dict[tuple[str, str, str], dict[str, int]] = defaultdict(lambda: {"n_sites": 0, "n_peaks": 0})

    files = overview_files(bindetect_dir)
    for i, overview_path in enumerate(files, start=1):
        motif_id = motif_id_from_overview(overview_path)
        family = motif_to_family.get(motif_id)
        if family is None or family == "Other":
            continue
        overview = pd.read_csv(overview_path, sep="\t", usecols=OVERVIEW_COLS)
        for col in LOG2FC_COLS:
            overview[col] = pd.to_numeric(overview[col], errors="coerce")
        for region, peak_to_genes in region_peak_gene_links.items():
            motif_row, gene_counts = summarize_motif_region(motif_id, family, overview, region, peak_to_genes)
            if motif_row is None:
                continue
            motif_rows.append(motif_row)
            for gene, counts in gene_counts.items():
                key = (region, family, gene)
                family_gene_counts[key]["n_sites"] += counts["n_sites"]
                family_gene_counts[key]["n_peaks"] += counts["n_peaks"]
        print(f"Processed regional TOBIAS overview {i}/{len(files)}: {motif_id}", flush=True)

    motif_rows = sorted(motif_rows, key=order_key)
    family_rows = summarize_family_rows(motif_rows, family_gene_counts, target_genes)

    family_by_gene_rows: list[dict[str, object]] = []
    for region in ["promoter", "tss20kb_nonpromoter", "tss20kb_distal_only", "tss20kb_all"]:
        for family in FAMILY_ORDER:
            for gene in target_genes:
                counts = family_gene_counts.get((region, family, gene), {"n_sites": 0, "n_peaks": 0})
                family_by_gene_rows.append(
                    {
                        "region": region,
                        "region_label": REGION_LABELS[region],
                        "family": family,
                        "gene": gene,
                        "hit": counts["n_sites"] > 0,
                        "n_sites": counts["n_sites"],
                        "n_peak_motif_pairs": counts["n_peaks"],
                    }
                )

    write_table(
        outdir / "regional_candidate_hocomoco_motif_summary.tsv",
        motif_rows,
        [
            "region",
            "region_label",
            "motif_id",
            "family",
            "n_sites",
            "n_peaks",
            "n_target_genes",
            "median_WT_KO_log2fc",
            "mean_WT_KO_log2fc",
            "median_WT_NLS_log2fc",
            "mean_WT_NLS_log2fc",
            "median_KO_NLS_log2fc",
            "mean_KO_NLS_log2fc",
        ],
    )
    write_table(
        outdir / "regional_candidate_hocomoco_family_summary.tsv",
        family_rows,
        [
            "region",
            "region_label",
            "family",
            "n_motifs_with_sites",
            "n_sites",
            "n_peaks_motif_summed",
            "target_genes_with_hit",
            "target_genes_total",
            "median_motif_WT_KO_log2fc",
            "mean_motif_WT_KO_log2fc",
            "median_motif_WT_NLS_log2fc",
            "mean_motif_WT_NLS_log2fc",
            "median_motif_KO_NLS_log2fc",
            "mean_motif_KO_NLS_log2fc",
        ],
    )
    write_table(
        outdir / "regional_candidate_hocomoco_family_by_gene.tsv",
        family_by_gene_rows,
        ["region", "region_label", "family", "gene", "hit", "n_sites", "n_peak_motif_pairs"],
    )
    write_readme(outdir)
    print(f"Wrote regional TOBIAS target summaries to {outdir}")


if __name__ == "__main__":
    main()
