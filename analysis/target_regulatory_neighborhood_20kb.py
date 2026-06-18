#!/usr/bin/env python3
"""Target-gene TSS-centered +/-20 kb ATAC and motif sensitivity summary."""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from atac_motif_enrichment import (
    DEFAULT_REGEX,
    background_freq,
    encode_sequences,
    family_from_name,
    parse_fasta,
    parse_meme,
    prepare_pwm,
    scan_pwm_presence,
)
from deeper_motif_enrichment import (
    DA_TARGET_CONTRASTS,
    interval_overlap,
    parse_gtf_genes,
    promoter_interval,
    read_edgeR_tables,
    read_rna_results,
    read_target_table,
    target_rna_direction,
)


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
LINK_CLASS_ORDER = ["promoter", "gene_body", "distal_tss20kb"]
LINK_CLASS_LABELS = {
    "promoter": "Promoter",
    "gene_body": "Gene body",
    "distal_tss20kb": "Distal +/-20 kb",
}
LINK_CLASS_COLORS = {
    "promoter": "#2c7fb8",
    "gene_body": "#7fcdbb",
    "distal_tss20kb": "#fdae61",
}
GROUP_COLORS = {
    "ECM_niche": "#8da0cb",
    "pluripotency_lineage_TF": "#66c2a5",
    "mechanosensing_adhesion": "#fc8d62",
}


def write_table(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def select_target_gene_records(genes: list[dict[str, object]], target_order: list[str]) -> dict[str, dict[str, object]]:
    target_set = set(target_order)
    selected: dict[str, dict[str, object]] = {}
    for gene in genes:
        name = str(gene["gene_name"])
        if name not in target_set:
            continue
        current = selected.get(name)
        if current is None or (current.get("gene_type") != "protein_coding" and gene.get("gene_type") == "protein_coding"):
            selected[name] = gene
    missing = [gene for gene in target_order if gene not in selected]
    if missing:
        raise SystemExit(f"Missing target genes in GTF: {', '.join(missing)}")
    return selected


def tss_window_interval(gene: dict[str, object], window: int) -> tuple[int, int]:
    tss = int(gene["tss"])
    return max(0, tss - window), tss + window + 1


def strand_signed_distance(gene: dict[str, object], peak_start: int, peak_end: int) -> int:
    midpoint = (peak_start + peak_end) // 2
    raw = midpoint - int(gene["tss"])
    return raw if str(gene["strand"]) == "+" else -raw


def peak_link_class(
    gene: dict[str, object],
    peak_start: int,
    peak_end: int,
    promoter_upstream: int,
    promoter_downstream: int,
) -> tuple[str, int, int]:
    prom_start, prom_end = promoter_interval(gene, promoter_upstream, promoter_downstream)
    prom_overlap = interval_overlap(peak_start, peak_end, prom_start, prom_end)
    body_overlap = interval_overlap(peak_start, peak_end, int(gene["start"]), int(gene["end"]))
    if prom_overlap > 0:
        return "promoter", prom_overlap, body_overlap
    if body_overlap > 0:
        return "gene_body", prom_overlap, body_overlap
    return "distal_tss20kb", prom_overlap, body_overlap


def da_direction(peak: dict[str, object], contrast: str, fdr_cutoff: float) -> str:
    fdr = float(peak.get(f"{contrast}_FDR", math.nan))
    logfc = float(peak.get(f"{contrast}_logFC", math.nan))
    if math.isnan(fdr) or math.isnan(logfc) or fdr >= fdr_cutoff or logfc == 0:
        return "none"
    return "gain" if logfc > 0 else "loss"


def build_peak_links(
    peak_order: list[str],
    peaks: dict[str, dict[str, object]],
    target_order: list[str],
    target_gene_records: dict[str, dict[str, object]],
    gene_groups: dict[str, str],
    rna: dict[str, dict[str, object]],
    window: int,
    promoter_upstream: int,
    promoter_downstream: int,
    fdr_cutoff: float,
) -> tuple[list[dict[str, object]], dict[str, list[str]]]:
    peaks_by_chrom: dict[str, list[str]] = defaultdict(list)
    for peak_id in peak_order:
        peaks_by_chrom[str(peaks[peak_id]["chrom"])].append(peak_id)

    rows: list[dict[str, object]] = []
    gene_to_peaks: dict[str, list[str]] = defaultdict(list)
    for gene_name in target_order:
        gene = target_gene_records[gene_name]
        start, end = tss_window_interval(gene, window)
        for peak_id in peaks_by_chrom.get(str(gene["chrom"]), []):
            peak = peaks[peak_id]
            peak_start = int(peak["start"])
            peak_end = int(peak["end"])
            if interval_overlap(peak_start, peak_end, start, end) == 0:
                continue
            link_class, promoter_overlap_bp, gene_body_overlap_bp = peak_link_class(
                gene, peak_start, peak_end, promoter_upstream, promoter_downstream
            )
            signed_distance = strand_signed_distance(gene, peak_start, peak_end)
            gene_to_peaks[gene_name].append(peak_id)
            row = {
                "gene": gene_name,
                "gene_group": gene_groups.get(gene_name, ""),
                "peak_id": peak_id,
                "chrom": peak["chrom"],
                "start": peak_start,
                "end": peak_end,
                "strand": gene["strand"],
                "tss": gene["tss"],
                "tss_window_start": start,
                "tss_window_end": end,
                "link_class": link_class,
                "signed_distance_to_tss": signed_distance,
                "abs_distance_to_tss": abs(signed_distance),
                "promoter_overlap_bp": promoter_overlap_bp,
                "gene_body_overlap_bp": gene_body_overlap_bp,
            }
            for contrast in DA_TARGET_CONTRASTS:
                row[f"{contrast}_logFC"] = peak.get(f"{contrast}_logFC", math.nan)
                row[f"{contrast}_FDR"] = peak.get(f"{contrast}_FDR", math.nan)
                row[f"{contrast}_DA_direction"] = da_direction(peak, contrast, fdr_cutoff)
                row[f"{contrast}_rna_direction"] = target_rna_direction(rna, gene_name, contrast)
            rows.append(row)
    return rows, gene_to_peaks


def summarize_genes(
    target_order: list[str],
    target_gene_records: dict[str, dict[str, object]],
    gene_groups: dict[str, str],
    links: list[dict[str, object]],
    rna: dict[str, dict[str, object]],
    fdr_cutoff: float,
) -> list[dict[str, object]]:
    by_gene: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in links:
        by_gene[str(row["gene"])].append(row)

    rows: list[dict[str, object]] = []
    for order, gene_name in enumerate(target_order, start=1):
        gene_links = by_gene.get(gene_name, [])
        unique_peaks = sorted({str(row["peak_id"]) for row in gene_links})
        row: dict[str, object] = {
            "target_order": order,
            "gene": gene_name,
            "gene_group": gene_groups.get(gene_name, ""),
            "chrom": target_gene_records[gene_name]["chrom"],
            "tss": target_gene_records[gene_name]["tss"],
            "strand": target_gene_records[gene_name]["strand"],
            "n_tss20kb_peaks": len(unique_peaks),
        }
        for link_class in LINK_CLASS_ORDER:
            row[f"n_{link_class}_peaks"] = len({str(x["peak_id"]) for x in gene_links if x["link_class"] == link_class})
        for contrast in DA_TARGET_CONTRASTS:
            rna_row = rna.get(gene_name, {})
            row[f"{contrast}_rna_log2FC"] = rna_row.get(f"{contrast}_rna_log2FC", math.nan)
            row[f"{contrast}_rna_padj"] = rna_row.get(f"{contrast}_rna_padj", math.nan)
            row[f"{contrast}_rna_direction"] = target_rna_direction(rna, gene_name, contrast)
            for direction in ("gain", "loss"):
                selected = [
                    x
                    for x in gene_links
                    if x.get(f"{contrast}_DA_direction") == direction
                    and float(x.get(f"{contrast}_FDR", math.nan)) < fdr_cutoff
                ]
                row[f"{contrast}_{direction}_DA_peaks"] = len({str(x["peak_id"]) for x in selected})
            da_rows = [x for x in gene_links if x.get(f"{contrast}_DA_direction") in {"gain", "loss"}]
            if da_rows:
                best = min(da_rows, key=lambda x: float(x.get(f"{contrast}_FDR", math.inf)))
                row[f"{contrast}_best_DA_peak_id"] = best["peak_id"]
                row[f"{contrast}_best_DA_FDR"] = best[f"{contrast}_FDR"]
                row[f"{contrast}_best_DA_logFC"] = best[f"{contrast}_logFC"]
                row[f"{contrast}_best_DA_link_class"] = best["link_class"]
                row[f"{contrast}_best_DA_abs_distance_to_tss"] = best["abs_distance_to_tss"]
            else:
                row[f"{contrast}_best_DA_peak_id"] = ""
                row[f"{contrast}_best_DA_FDR"] = math.nan
                row[f"{contrast}_best_DA_logFC"] = math.nan
                row[f"{contrast}_best_DA_link_class"] = ""
                row[f"{contrast}_best_DA_abs_distance_to_tss"] = math.nan
        rows.append(row)
    return rows


def scan_family_hits(
    linked_peak_ids: list[str],
    fasta_path: Path,
    motifs_path: Path,
    motif_regex: str,
    relative_threshold: float,
    pseudocount: float,
) -> tuple[dict[str, set[str]], dict[str, int]]:
    fasta_peak_ids, fasta_seqs = parse_fasta(fasta_path)
    fasta_map = dict(zip(fasta_peak_ids, fasta_seqs))
    peak_ids = [peak_id for peak_id in linked_peak_ids if peak_id in fasta_map]
    seqs = [fasta_map[peak_id] for peak_id in peak_ids]
    if not peak_ids:
        return {}, {}

    encoded, starts, lengths = encode_sequences(seqs)
    bg = background_freq(seqs)
    motif_filter = re.compile(motif_regex, re.IGNORECASE)
    motifs = [
        motif
        for motif in parse_meme(motifs_path)
        if motif_filter.search(motif["motif_id"]) or motif_filter.search(motif["motif_name"])
    ]

    family_hits: dict[str, set[str]] = defaultdict(set)
    family_motif_counts: dict[str, int] = defaultdict(int)
    for idx, motif in enumerate(motifs, start=1):
        family = family_from_name(str(motif["motif_name"]))
        if family == "Other":
            continue
        pwm, min_score, max_score = prepare_pwm(motif["matrix"], bg, pseudocount)
        hits = scan_pwm_presence(encoded, starts, lengths, pwm, min_score, max_score, relative_threshold)
        for peak_id in np.array(peak_ids, dtype=object)[hits]:
            family_hits[family].add(str(peak_id))
        family_motif_counts[family] += 1
        print(f"Scanned target-neighborhood motif {idx}/{len(motifs)}: {motif['motif_name']}", flush=True)
    return family_hits, family_motif_counts


def summarize_family_by_gene(
    target_order: list[str],
    gene_groups: dict[str, str],
    gene_to_peaks: dict[str, list[str]],
    links: list[dict[str, object]],
    family_hits: dict[str, set[str]],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    link_by_gene_peak: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    for row in links:
        link_by_gene_peak[(str(row["gene"]), str(row["peak_id"]))].append(row)

    family_rows: list[dict[str, object]] = []
    for family in FAMILY_ORDER:
        hit_peaks = family_hits.get(family, set())
        for gene in target_order:
            peak_ids = sorted(set(gene_to_peaks.get(gene, [])))
            gene_hit_peaks = [peak_id for peak_id in peak_ids if peak_id in hit_peaks]
            row: dict[str, object] = {
                "family": family,
                "gene": gene,
                "gene_group": gene_groups.get(gene, ""),
                "hit": bool(gene_hit_peaks),
                "n_linked_peaks": len(peak_ids),
                "n_family_hit_peaks": len(gene_hit_peaks),
                "family_hit_peak_fraction": len(gene_hit_peaks) / len(peak_ids) if peak_ids else 0.0,
            }
            for contrast in DA_TARGET_CONTRASTS:
                for direction in ("gain", "loss"):
                    count = 0
                    for peak_id in gene_hit_peaks:
                        count += any(
                            x.get(f"{contrast}_DA_direction") == direction
                            for x in link_by_gene_peak.get((gene, peak_id), [])
                        )
                    row[f"{contrast}_{direction}_family_hit_DA_peaks"] = count
            family_rows.append(row)

    summary_rows: list[dict[str, object]] = []
    for family in FAMILY_ORDER:
        rows = [row for row in family_rows if row["family"] == family]
        summary: dict[str, object] = {
            "family": family,
            "genes_with_any_hit": sum(1 for row in rows if row["hit"]),
            "genes_total": len(rows),
            "unique_family_hit_peaks": len(family_hits.get(family, set())),
            "total_gene_peak_hits": sum(int(row["n_family_hit_peaks"]) for row in rows),
            "mean_gene_hit_peak_fraction": float(np.mean([float(row["family_hit_peak_fraction"]) for row in rows]))
            if rows
            else math.nan,
        }
        for contrast in DA_TARGET_CONTRASTS:
            for direction in ("gain", "loss"):
                summary[f"{contrast}_{direction}_family_hit_DA_peaks"] = sum(
                    int(row[f"{contrast}_{direction}_family_hit_DA_peaks"]) for row in rows
                )
        summary_rows.append(summary)
    return family_rows, summary_rows


def read_promoter_family_summary(path: Path) -> dict[str, int]:
    if not path.exists():
        return {}
    out = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            out[row["family"]] = int(row["genes_with_any_hit"])
    return out


def plot_sensitivity(
    out_prefix: Path,
    target_order: list[str],
    gene_groups: dict[str, str],
    gene_summary: list[dict[str, object]],
    family_by_gene: list[dict[str, object]],
    family_summary: list[dict[str, object]],
    promoter_family_hits: dict[str, int],
) -> None:
    gene_index = {gene: i for i, gene in enumerate(target_order)}
    family_index = {family: i for i, family in enumerate(FAMILY_ORDER)}

    fig = plt.figure(figsize=(14, 10), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[1.15, 1.0])
    ax_bar = fig.add_subplot(gs[0, 0])
    ax_da = fig.add_subplot(gs[0, 1])
    ax_heat = fig.add_subplot(gs[1, 0])
    ax_cov = fig.add_subplot(gs[1, 1])

    y = np.arange(len(target_order))
    left = np.zeros(len(target_order))
    summary_by_gene = {str(row["gene"]): row for row in gene_summary}
    for link_class in LINK_CLASS_ORDER:
        values = np.array([int(summary_by_gene[gene].get(f"n_{link_class}_peaks", 0)) for gene in target_order])
        ax_bar.barh(
            y,
            values,
            left=left,
            label=LINK_CLASS_LABELS[link_class],
            color=LINK_CLASS_COLORS[link_class],
            edgecolor="white",
            linewidth=0.7,
        )
        left += values
    ax_bar.set_yticks(y)
    ax_bar.set_yticklabels(target_order, fontsize=8)
    ax_bar.invert_yaxis()
    ax_bar.set_xlabel("Consensus ATAC peaks linked to TSS +/-20 kb")
    ax_bar.set_title("A. Target regulatory-neighborhood size", loc="left", fontsize=11, fontweight="bold")
    ax_bar.legend(frameon=False, fontsize=8, ncol=3, loc="lower right")
    for tick, gene in zip(ax_bar.get_yticklabels(), target_order):
        tick.set_color(GROUP_COLORS.get(gene_groups.get(gene, ""), "#333333"))

    da_columns = [
        ("KO_vs_WT_gain_DA_peaks", "KO gain"),
        ("KO_vs_WT_loss_DA_peaks", "KO loss"),
        ("NLS_vs_WT_gain_DA_peaks", "NLS gain"),
        ("NLS_vs_WT_loss_DA_peaks", "NLS loss"),
    ]
    da_matrix = np.zeros((len(target_order), len(da_columns)))
    for i, gene in enumerate(target_order):
        row = summary_by_gene[gene]
        da_matrix[i, :] = [int(row.get(field, 0)) for field, _ in da_columns]
    vmax = max(1, int(np.nanmax(da_matrix)))
    im_da = ax_da.imshow(da_matrix, aspect="auto", cmap="YlOrRd", vmin=0, vmax=vmax)
    ax_da.set_xticks(np.arange(len(da_columns)))
    ax_da.set_xticklabels([label for _, label in da_columns], rotation=35, ha="right", fontsize=8)
    ax_da.set_yticks(np.arange(len(target_order)))
    ax_da.set_yticklabels(target_order, fontsize=8)
    ax_da.set_title("B. Differentially accessible peaks in the window", loc="left", fontsize=11, fontweight="bold")
    for i in range(da_matrix.shape[0]):
        for j in range(da_matrix.shape[1]):
            value = int(da_matrix[i, j])
            if value:
                ax_da.text(j, i, str(value), ha="center", va="center", fontsize=7, color="black")
    plt.colorbar(im_da, ax=ax_da, fraction=0.046, pad=0.04, label="DA peak count")

    motif_matrix = np.zeros((len(FAMILY_ORDER), len(target_order)))
    for row in family_by_gene:
        family = str(row["family"])
        gene = str(row["gene"])
        if family in family_index and gene in gene_index:
            motif_matrix[family_index[family], gene_index[gene]] = int(row["n_family_hit_peaks"])
    im_heat = ax_heat.imshow(motif_matrix, aspect="auto", cmap="BuPu", vmin=0, vmax=max(1, np.nanpercentile(motif_matrix, 95)))
    ax_heat.set_xticks(np.arange(len(target_order)))
    ax_heat.set_xticklabels(target_order, rotation=45, ha="right", fontsize=8)
    ax_heat.set_yticks(np.arange(len(FAMILY_ORDER)))
    ax_heat.set_yticklabels(FAMILY_ORDER, fontsize=8)
    ax_heat.set_title("C. TF-family motif occurrence across linked ATAC peaks", loc="left", fontsize=11, fontweight="bold")
    for i in range(motif_matrix.shape[0]):
        for j in range(motif_matrix.shape[1]):
            value = int(motif_matrix[i, j])
            if value:
                ax_heat.text(j, i, str(value), ha="center", va="center", fontsize=6.5, color="#111111")
    plt.colorbar(im_heat, ax=ax_heat, fraction=0.046, pad=0.04, label="Linked peaks with family motif")

    family_summary_by_family = {str(row["family"]): row for row in family_summary}
    x = np.arange(len(FAMILY_ORDER))
    promoter_values = [promoter_family_hits.get(family, 0) for family in FAMILY_ORDER]
    tss_values = [int(family_summary_by_family[family]["genes_with_any_hit"]) for family in FAMILY_ORDER]
    ax_cov.plot(x, promoter_values, marker="o", color="#636363", linewidth=1.5, label="Promoter -1 kb/+100 bp")
    ax_cov.plot(x, tss_values, marker="o", color="#1b9e77", linewidth=1.8, label="TSS +/-20 kb linked ATAC")
    for xi, pval, tval in zip(x, promoter_values, tss_values):
        ax_cov.vlines(xi, min(pval, tval), max(pval, tval), color="#bdbdbd", linewidth=1)
    ax_cov.set_xticks(x)
    ax_cov.set_xticklabels(FAMILY_ORDER, rotation=45, ha="right", fontsize=8)
    ax_cov.set_ylim(-0.5, len(target_order) + 0.5)
    ax_cov.set_ylabel("Target genes with >=1 family hit")
    ax_cov.set_title("D. Promoter versus 20 kb sensitivity", loc="left", fontsize=11, fontweight="bold")
    ax_cov.legend(frameon=False, fontsize=8, loc="lower left")
    ax_cov.grid(axis="y", color="#e5e5e5", linewidth=0.7)

    fig.suptitle(
        "Target-gene TSS-centered +/-20 kb regulatory-neighborhood sensitivity",
        fontsize=14,
        fontweight="bold",
    )
    fig.text(
        0.01,
        0.01,
        "Motif occurrence is summarized descriptively at family level using the same JASPAR vertebrate PWM scan as the promoter analysis.",
        fontsize=8,
        color="#4d4d4d",
    )
    for suffix in (".png", ".pdf"):
        fig.savefig(out_prefix.with_suffix(suffix), dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_readme(outdir: Path, window: int, n_links: int, n_unique_peaks: int, n_da_ko: int, n_da_nls: int) -> None:
    text = f"""# Target-gene +/-{window // 1000} kb regulatory-neighborhood sensitivity

This analysis links reconstructed consensus ATAC peaks to the 18 target genes when a peak overlaps a TSS-centered +/-{window // 1000} kb interval. Peaks are annotated as promoter-proximal, gene-body, or distal-within-window links, then summarized for differential accessibility and TF-family motif occurrence.

Key counts:

- Peak-gene links: {n_links}
- Unique linked ATAC peaks: {n_unique_peaks}
- Linked KO vs WT DA peaks: {n_da_ko}
- Linked NLS vs WT DA peaks: {n_da_nls}

This layer is a sensitivity analysis relative to the narrower TSS -1 kb/+100 bp promoter window. It asks whether expanding to a broader regulatory neighborhood changes the TF-family and accessibility patterns around the 18-gene set.
"""
    (outdir / "README.md").write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--edgeR-dir", default="results/atac_reanalysis/edgeR_no_WT3_KO2")
    parser.add_argument("--tfbs-dir", default="results/atac_tfbs/edgeR_no_WT3_KO2")
    parser.add_argument("--gtf", default="resources/gencode.vM25.annotation.gtf.gz")
    parser.add_argument("--rna-dir", default="results/rna_d0_deseq2_replicate_condition")
    parser.add_argument("--target-table", default="results/rna_d0_deseq2_replicate_condition/rna_d0_target_genes_DESeq2_compact.tsv")
    parser.add_argument("--motifs", default="resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt")
    parser.add_argument("--promoter-summary", default="results/promoter_enrichment/target_promoter_tfbs_family_summary.tsv")
    parser.add_argument("--outdir", default="results/target_regulatory_neighborhood_20kb")
    parser.add_argument("--window", type=int, default=20000)
    parser.add_argument("--promoter-upstream", type=int, default=1000)
    parser.add_argument("--promoter-downstream", type=int, default=100)
    parser.add_argument("--da-fdr", type=float, default=0.05)
    parser.add_argument("--relative-threshold", type=float, default=0.90)
    parser.add_argument("--pseudocount", type=float, default=1e-4)
    parser.add_argument("--motif-regex", default=DEFAULT_REGEX)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    target_order, gene_groups, _ids = read_target_table(Path(args.target_table))
    genes = parse_gtf_genes(Path(args.gtf))
    rna = read_rna_results(Path(args.rna_dir), genes)
    target_gene_records = select_target_gene_records(genes, target_order)
    peak_order, peaks = read_edgeR_tables(Path(args.edgeR_dir))

    links, gene_to_peaks = build_peak_links(
        peak_order,
        peaks,
        target_order,
        target_gene_records,
        gene_groups,
        rna,
        args.window,
        args.promoter_upstream,
        args.promoter_downstream,
        args.da_fdr,
    )
    gene_summary = summarize_genes(target_order, target_gene_records, gene_groups, links, rna, args.da_fdr)

    linked_peak_ids = sorted({str(row["peak_id"]) for row in links})
    family_hits, _family_motif_counts = scan_family_hits(
        linked_peak_ids,
        Path(args.tfbs_dir) / "tested_background_peaks.fa",
        Path(args.motifs),
        args.motif_regex,
        args.relative_threshold,
        args.pseudocount,
    )
    family_by_gene, family_summary = summarize_family_by_gene(
        target_order,
        gene_groups,
        gene_to_peaks,
        links,
        family_hits,
    )
    promoter_family_hits = read_promoter_family_summary(Path(args.promoter_summary))

    write_table(
        outdir / "target_tss20kb_peak_links.tsv",
        links,
        [
            "gene",
            "gene_group",
            "peak_id",
            "chrom",
            "start",
            "end",
            "strand",
            "tss",
            "tss_window_start",
            "tss_window_end",
            "link_class",
            "signed_distance_to_tss",
            "abs_distance_to_tss",
            "promoter_overlap_bp",
            "gene_body_overlap_bp",
            "KO_vs_WT_logFC",
            "KO_vs_WT_FDR",
            "KO_vs_WT_DA_direction",
            "KO_vs_WT_rna_direction",
            "NLS_vs_WT_logFC",
            "NLS_vs_WT_FDR",
            "NLS_vs_WT_DA_direction",
            "NLS_vs_WT_rna_direction",
        ],
    )
    write_table(
        outdir / "target_tss20kb_gene_summary.tsv",
        gene_summary,
        [
            "target_order",
            "gene",
            "gene_group",
            "chrom",
            "tss",
            "strand",
            "n_tss20kb_peaks",
            "n_promoter_peaks",
            "n_gene_body_peaks",
            "n_distal_tss20kb_peaks",
            "KO_vs_WT_rna_log2FC",
            "KO_vs_WT_rna_padj",
            "KO_vs_WT_rna_direction",
            "KO_vs_WT_gain_DA_peaks",
            "KO_vs_WT_loss_DA_peaks",
            "KO_vs_WT_best_DA_peak_id",
            "KO_vs_WT_best_DA_FDR",
            "KO_vs_WT_best_DA_logFC",
            "KO_vs_WT_best_DA_link_class",
            "KO_vs_WT_best_DA_abs_distance_to_tss",
            "NLS_vs_WT_rna_log2FC",
            "NLS_vs_WT_rna_padj",
            "NLS_vs_WT_rna_direction",
            "NLS_vs_WT_gain_DA_peaks",
            "NLS_vs_WT_loss_DA_peaks",
            "NLS_vs_WT_best_DA_peak_id",
            "NLS_vs_WT_best_DA_FDR",
            "NLS_vs_WT_best_DA_logFC",
            "NLS_vs_WT_best_DA_link_class",
            "NLS_vs_WT_best_DA_abs_distance_to_tss",
        ],
    )
    write_table(
        outdir / "target_tss20kb_family_by_gene.tsv",
        family_by_gene,
        [
            "family",
            "gene",
            "gene_group",
            "hit",
            "n_linked_peaks",
            "n_family_hit_peaks",
            "family_hit_peak_fraction",
            "KO_vs_WT_gain_family_hit_DA_peaks",
            "KO_vs_WT_loss_family_hit_DA_peaks",
            "NLS_vs_WT_gain_family_hit_DA_peaks",
            "NLS_vs_WT_loss_family_hit_DA_peaks",
        ],
    )
    write_table(
        outdir / "target_tss20kb_family_summary.tsv",
        family_summary,
        [
            "family",
            "genes_with_any_hit",
            "genes_total",
            "unique_family_hit_peaks",
            "total_gene_peak_hits",
            "mean_gene_hit_peak_fraction",
            "KO_vs_WT_gain_family_hit_DA_peaks",
            "KO_vs_WT_loss_family_hit_DA_peaks",
            "NLS_vs_WT_gain_family_hit_DA_peaks",
            "NLS_vs_WT_loss_family_hit_DA_peaks",
        ],
    )
    comparison_rows = []
    family_summary_lookup = {str(row["family"]): row for row in family_summary}
    for family in FAMILY_ORDER:
        tss_hits = int(family_summary_lookup[family]["genes_with_any_hit"])
        promoter_hits = promoter_family_hits.get(family, 0)
        comparison_rows.append(
            {
                "family": family,
                "promoter_genes_with_any_hit": promoter_hits,
                "tss20kb_genes_with_any_hit": tss_hits,
                "delta_tss20kb_minus_promoter": tss_hits - promoter_hits,
            }
        )
    write_table(
        outdir / "target_tss20kb_promoter_comparison.tsv",
        comparison_rows,
        ["family", "promoter_genes_with_any_hit", "tss20kb_genes_with_any_hit", "delta_tss20kb_minus_promoter"],
    )

    plot_sensitivity(
        outdir / "target_tss20kb_sensitivity",
        target_order,
        gene_groups,
        gene_summary,
        family_by_gene,
        family_summary,
        promoter_family_hits,
    )

    n_da_ko = len({str(row["peak_id"]) for row in links if row.get("KO_vs_WT_DA_direction") in {"gain", "loss"}})
    n_da_nls = len({str(row["peak_id"]) for row in links if row.get("NLS_vs_WT_DA_direction") in {"gain", "loss"}})
    write_readme(outdir, args.window, len(links), len(linked_peak_ids), n_da_ko, n_da_nls)
    print(f"Wrote target regulatory-neighborhood sensitivity to {outdir}")


if __name__ == "__main__":
    main()
