#!/usr/bin/env python3
"""All-HOCOMOCO sensitivity scan for 18-gene TSS-centered target neighborhoods.

This is a target-neighborhood control for the candidate-family analysis. It
scans every HOCOMOCO motif across the ATAC peaks linked to the 18 target genes,
collapses motif calls by HOCOMOCO motif cluster, and reports where the
candidate families fall in the full motif universe.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import tempfile
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="pg_mplconfig_"))
os.environ.setdefault("XDG_CACHE_HOME", tempfile.mkdtemp(prefix="pg_xdg_cache_"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from atac_motif_enrichment import (
    background_freq,
    encode_sequences,
    family_from_name,
    parse_fasta,
    parse_meme,
    prepare_pwm,
    scan_pwm_presence,
)


REGIONS = ["all", "promoter", "nonpromoter", "distal_only"]
REGION_LABELS = {
    "all": "All +/-20 kb linked",
    "promoter": "Promoter",
    "nonpromoter": "Non-promoter +/-20 kb",
    "distal_only": "Distal-only +/-20 kb",
}
CANDIDATE_FAMILY_ORDER = [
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


def read_links(path: Path) -> tuple[dict[str, dict[str, set[str]]], list[str]]:
    region_to_peak_genes: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    target_order: list[str] = []
    seen_genes: set[str] = set()
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            peak_id = row["peak_id"]
            gene = row["gene"]
            link_class = row["link_class"]
            if gene not in seen_genes:
                target_order.append(gene)
                seen_genes.add(gene)
            region_to_peak_genes["all"][peak_id].add(gene)
            if link_class == "promoter":
                region_to_peak_genes["promoter"][peak_id].add(gene)
            else:
                region_to_peak_genes["nonpromoter"][peak_id].add(gene)
            if link_class == "distal_tss20kb":
                region_to_peak_genes["distal_only"][peak_id].add(gene)
    return {region: dict(peaks) for region, peaks in region_to_peak_genes.items()}, target_order


def read_cluster_map(path: Path) -> dict[str, dict[str, str]]:
    mapping: dict[str, dict[str, str]] = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            representative = row["Representative_Motif"]
            motifs = [representative]
            motifs.extend(x.strip() for x in row["Clustered_Motifs"].split(";") if x.strip())
            metadata = {
                "hocomoco_cluster_id": representative,
                "hocomoco_representative_motif": representative,
                "hocomoco_cluster_size": row["Cluster_Size"],
                "hocomoco_primary_family": row["Primary_Family"],
                "hocomoco_primary_subfamily": row["Primary_Subfamily"],
                "hocomoco_representative_gene": row["Representative_Motif_Gene_Symbol"],
                "hocomoco_cluster_gene_symbols": row["Clustered_Motifs_Gene_Symbols"],
            }
            for motif_id in set(motifs):
                mapping[motif_id] = dict(metadata)
    return mapping


def write_table(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def select_peak_sequences(
    fasta: Path,
    linked_peaks: set[str],
) -> tuple[list[str], list[str]]:
    peak_ids, seqs = parse_fasta(fasta)
    seq_by_peak = dict(zip(peak_ids, seqs))
    missing = sorted(linked_peaks - set(seq_by_peak))
    if missing:
        raise SystemExit(f"Missing {len(missing)} linked peaks from FASTA, for example: {', '.join(missing[:5])}")
    selected = sorted(linked_peaks)
    return selected, [seq_by_peak[peak_id] for peak_id in selected]


def region_hits(
    hits: np.ndarray,
    peak_order: list[str],
    region_to_peak_genes: dict[str, dict[str, set[str]]],
) -> dict[str, dict[str, set[str]]]:
    peak_hit_lookup = {peak_id: bool(hits[i]) for i, peak_id in enumerate(peak_order)}
    out: dict[str, dict[str, set[str]]] = {}
    for region in REGIONS:
        peaks_with_hit: set[str] = set()
        genes_with_hit: set[str] = set()
        for peak_id, genes in region_to_peak_genes.get(region, {}).items():
            if peak_hit_lookup.get(peak_id, False):
                peaks_with_hit.add(peak_id)
                genes_with_hit.update(genes)
        out[region] = {"peaks": peaks_with_hit, "genes": genes_with_hit}
    return out


def scan_all_motifs(
    motifs_path: Path,
    peak_order: list[str],
    seqs: list[str],
    region_to_peak_genes: dict[str, dict[str, set[str]]],
    cluster_map: dict[str, dict[str, str]],
    threshold: float,
    pseudocount: float,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    motifs = parse_meme(motifs_path)
    bg = background_freq(seqs)
    encoded, starts, lengths = encode_sequences(seqs)

    motif_rows: list[dict[str, object]] = []
    cluster_regions: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    cluster_metadata: dict[str, dict[str, str]] = {}
    cluster_candidate_families: dict[str, set[str]] = defaultdict(set)
    cluster_motifs_seen: dict[str, set[str]] = defaultdict(set)
    cluster_motifs_hit: dict[str, set[str]] = defaultdict(set)

    for i, motif in enumerate(motifs, start=1):
        family = family_from_name(motif["motif_name"])
        cluster = cluster_map.get(motif["motif_id"])
        if cluster is None:
            cluster = {
                "hocomoco_cluster_id": motif["motif_id"],
                "hocomoco_representative_motif": motif["motif_id"],
                "hocomoco_cluster_size": "1",
                "hocomoco_primary_family": "",
                "hocomoco_primary_subfamily": "",
                "hocomoco_representative_gene": motif["motif_name"].split(".", 1)[0],
                "hocomoco_cluster_gene_symbols": motif["motif_name"].split(".", 1)[0],
            }
        cluster_id = cluster["hocomoco_cluster_id"]
        cluster_metadata.setdefault(cluster_id, cluster)
        cluster_motifs_seen[cluster_id].add(motif["motif_id"])
        if family != "Other":
            cluster_candidate_families[cluster_id].add(family)

        pwm, min_score, max_score = prepare_pwm(motif["matrix"], bg, pseudocount)
        hits = scan_pwm_presence(encoded, starts, lengths, pwm, min_score, max_score, threshold)
        regional = region_hits(hits, peak_order, region_to_peak_genes)
        if regional["all"]["peaks"]:
            cluster_motifs_hit[cluster_id].add(motif["motif_id"])
        for region in REGIONS:
            cluster_regions[cluster_id][f"{region}_peaks"].update(regional[region]["peaks"])
            cluster_regions[cluster_id][f"{region}_genes"].update(regional[region]["genes"])

        row: dict[str, object] = {
            "motif_id": motif["motif_id"],
            "motif_name": motif["motif_name"],
            "candidate_family": family,
            **cluster,
        }
        for region in REGIONS:
            row[f"{region}_peaks_with_hit"] = len(regional[region]["peaks"])
            row[f"{region}_genes_with_hit"] = len(regional[region]["genes"])
        motif_rows.append(row)

        if i % 100 == 0 or i == len(motifs):
            print(f"Scanned {i}/{len(motifs)} HOCOMOCO motifs", flush=True)

    cluster_rows: list[dict[str, object]] = []
    for cluster_id, metadata in cluster_metadata.items():
        candidate_families = sorted(
            cluster_candidate_families.get(cluster_id, set()),
            key=lambda x: CANDIDATE_FAMILY_ORDER.index(x) if x in CANDIDATE_FAMILY_ORDER else len(CANDIDATE_FAMILY_ORDER),
        )
        row: dict[str, object] = {
            **metadata,
            "candidate_families": ",".join(candidate_families) if candidate_families else "Other",
            "is_candidate_cluster": bool(candidate_families),
            "motifs_scanned_in_cluster": len(cluster_motifs_seen[cluster_id]),
            "motifs_with_any_target_hit": len(cluster_motifs_hit.get(cluster_id, set())),
        }
        for region in REGIONS:
            row[f"{region}_peaks_with_hit"] = len(cluster_regions[cluster_id][f"{region}_peaks"])
            row[f"{region}_genes_with_hit"] = len(cluster_regions[cluster_id][f"{region}_genes"])
        cluster_rows.append(row)

    cluster_rows.sort(
        key=lambda row: (
            -int(row["all_genes_with_hit"]),
            -int(row["all_peaks_with_hit"]),
            -int(row["motifs_with_any_target_hit"]),
            str(row["hocomoco_representative_gene"]),
        )
    )
    for rank, row in enumerate(cluster_rows, start=1):
        row["rank_by_all_target_genes"] = rank

    return motif_rows, cluster_rows


def plot_cluster_summary(cluster_rows: list[dict[str, object]], out_pdf: Path, top_n: int) -> None:
    top = cluster_rows[:top_n]
    candidate_best = [
        row for row in cluster_rows if row["is_candidate_cluster"] and int(row["all_genes_with_hit"]) > 0
    ][:24]

    fig = plt.figure(figsize=(10.5, 11.0), constrained_layout=False)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.35, 1.0], hspace=0.34)
    ax_top = fig.add_subplot(gs[0, 0])
    ax_cand = fig.add_subplot(gs[1, 0])

    labels = [
        f"{row['hocomoco_representative_gene']} ({row['hocomoco_primary_family'].split(' {', 1)[0]})"
        for row in top
    ]
    y = np.arange(len(top))
    colors = ["#3b7ea1" if row["is_candidate_cluster"] else "#c7c7c7" for row in top]
    ax_top.barh(y, [int(row["all_genes_with_hit"]) for row in top], color=colors, edgecolor="white", linewidth=0.6)
    ax_top.set_yticks(y)
    ax_top.set_yticklabels(labels, fontsize=7.2)
    ax_top.invert_yaxis()
    ax_top.set_xlim(0, 18.8)
    ax_top.set_xticks([0, 6, 12, 18])
    ax_top.set_xlabel("Target genes with >=1 motif hit in linked +/-20 kb ATAC peaks")
    ax_top.set_title("A. Top HOCOMOCO clusters in the 18-gene target neighborhoods", loc="left", fontweight="bold")
    ax_top.grid(axis="x", color="#e5e5e5", linewidth=0.7)
    for i, row in enumerate(top):
        x = int(row["all_genes_with_hit"])
        suffix = row["candidate_families"] if row["is_candidate_cluster"] else ""
        ax_top.text(min(x + 0.25, 18.25), i, f"{x}/18 {suffix}", va="center", fontsize=6.8)

    cand_labels = [
        f"#{int(row['rank_by_all_target_genes'])} {row['candidate_families']} / {row['hocomoco_representative_gene']}"
        for row in candidate_best
    ]
    y2 = np.arange(len(candidate_best))
    ax_cand.barh(
        y2,
        [int(row["all_genes_with_hit"]) for row in candidate_best],
        color="#3b7ea1",
        edgecolor="white",
        linewidth=0.6,
    )
    ax_cand.set_yticks(y2)
    ax_cand.set_yticklabels(cand_labels, fontsize=7.0)
    ax_cand.invert_yaxis()
    ax_cand.set_xlim(0, 18.8)
    ax_cand.set_xticks([0, 6, 12, 18])
    ax_cand.set_xlabel("Target genes with >=1 motif hit")
    ax_cand.set_title("B. Candidate-family clusters ranked within the full HOCOMOCO scan", loc="left", fontweight="bold")
    ax_cand.grid(axis="x", color="#e5e5e5", linewidth=0.7)
    for i, row in enumerate(candidate_best):
        x = int(row["all_genes_with_hit"])
        ax_cand.text(min(x + 0.25, 18.25), i, f"{x}/18", va="center", fontsize=6.8)

    fig.suptitle("All-HOCOMOCO target-neighborhood sensitivity scan", fontsize=15, fontweight="bold", y=0.98)
    fig.text(
        0.02,
        0.02,
        "All 1,595 HOCOMOCO v14 CORE motifs were scanned at relative PWM threshold 0.90 and collapsed by HOCOMOCO cluster. "
        "Blue bars indicate clusters containing one of the candidate TF-family motifs; grey bars indicate other motif clusters.",
        fontsize=8,
        color="#4d4d4d",
    )
    fig.subplots_adjust(left=0.34, right=0.98, top=0.93, bottom=0.07)
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)


def write_readme(outdir: Path, threshold: float) -> None:
    text = f"""# All-HOCOMOCO target-neighborhood sensitivity scan

This analysis scans the full HOCOMOCO v14 CORE motif collection across ATAC
peaks linked to the 18 target genes within TSS-centered +/-20 kb neighborhoods.
It is a sensitivity analysis for the candidate-family target-neighborhood panel.

Parameters:

- motif universe: all HOCOMOCO motifs in `resources/H14CORE_meme_format.meme`
- relative PWM threshold: {threshold}
- target region universe: promoter and non-promoter ATAC peaks linked to the 18 genes within +/-20 kb of the TSS
- redundancy handling: motif calls collapsed by HOCOMOCO cluster

Outputs:

- `all_hocomoco_tss20kb_motif_summary.tsv`: motif-level target-neighborhood hit summary.
- `all_hocomoco_tss20kb_cluster_summary.tsv`: cluster-collapsed full motif-universe summary.
- `all_hocomoco_tss20kb_cluster_sensitivity.pdf`: ranked cluster summary with candidate-family clusters highlighted.

Interpretation:

This is not a differential enrichment test. It asks whether the candidate
families remain visible when the 20 kb target-neighborhood scan is expanded from
the nominated families to the full HOCOMOCO motif universe.
"""
    (outdir / "README.md").write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--links", default="results/target_regulatory_neighborhood_20kb/target_tss20kb_peak_links.tsv")
    parser.add_argument("--fasta", default="results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.fa")
    parser.add_argument("--motifs", default="resources/H14CORE_meme_format.meme")
    parser.add_argument("--clusters", default="resources/H14CORE-CLUSTERED_cluster_list.tsv")
    parser.add_argument("--outdir", default="results/target_regulatory_neighborhood_20kb/all_hocomoco_sensitivity")
    parser.add_argument("--relative-threshold", type=float, default=0.90)
    parser.add_argument("--pseudocount", type=float, default=1e-4)
    parser.add_argument("--top-n", type=int, default=30)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    region_to_peak_genes, _target_order = read_links(Path(args.links))
    linked_peaks = set(region_to_peak_genes["all"])
    peak_order, seqs = select_peak_sequences(Path(args.fasta), linked_peaks)
    cluster_map = read_cluster_map(Path(args.clusters))

    motif_rows, cluster_rows = scan_all_motifs(
        Path(args.motifs),
        peak_order,
        seqs,
        region_to_peak_genes,
        cluster_map,
        args.relative_threshold,
        args.pseudocount,
    )

    common_region_fields = []
    for region in REGIONS:
        common_region_fields.extend([f"{region}_peaks_with_hit", f"{region}_genes_with_hit"])

    motif_fields = [
        "motif_id",
        "motif_name",
        "candidate_family",
        "hocomoco_cluster_id",
        "hocomoco_representative_motif",
        "hocomoco_cluster_size",
        "hocomoco_primary_family",
        "hocomoco_primary_subfamily",
        "hocomoco_representative_gene",
        "hocomoco_cluster_gene_symbols",
        *common_region_fields,
    ]
    cluster_fields = [
        "rank_by_all_target_genes",
        "hocomoco_cluster_id",
        "hocomoco_representative_motif",
        "hocomoco_cluster_size",
        "hocomoco_primary_family",
        "hocomoco_primary_subfamily",
        "hocomoco_representative_gene",
        "hocomoco_cluster_gene_symbols",
        "candidate_families",
        "is_candidate_cluster",
        "motifs_scanned_in_cluster",
        "motifs_with_any_target_hit",
        *common_region_fields,
    ]
    write_table(outdir / "all_hocomoco_tss20kb_motif_summary.tsv", motif_rows, motif_fields)
    write_table(outdir / "all_hocomoco_tss20kb_cluster_summary.tsv", cluster_rows, cluster_fields)
    plot_cluster_summary(cluster_rows, outdir / "all_hocomoco_tss20kb_cluster_sensitivity.pdf", args.top_n)
    write_readme(outdir, args.relative_threshold)
    print(f"Wrote all-HOCOMOCO target-neighborhood sensitivity to {outdir}")


if __name__ == "__main__":
    main()
