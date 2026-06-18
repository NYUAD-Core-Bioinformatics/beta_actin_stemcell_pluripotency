#!/usr/bin/env python3
"""Build a non-GRN evidence synthesis panel for TF-family regulatory evidence."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


FAMILY_ORDER = [
    "CDX",
    "MEF2",
    "TEAD/YAP",
    "STAT",
    "T-box",
    "KLF/SP",
    "PAX",
    "RUNX",
    "HAND",
    "SMAD",
    "AP-1",
    "SRF",
]
GLOBAL_SETS = [
    ("KO_vs_WT_gain", "KO gain"),
    ("KO_vs_WT_loss", "KO loss"),
    ("NLS_vs_WT_gain", "NLS gain"),
    ("NLS_vs_WT_loss", "NLS loss"),
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def as_float(value: object) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def indexed_summary(rows: list[dict[str, str]], value_field: str = "genes_with_any_hit") -> dict[str, float]:
    out = {}
    for row in rows:
        out[row["family"]] = as_float(row.get(value_field, 0))
    return out


def tobias_mean_changes(rows: list[dict[str, str]]) -> dict[str, dict[str, float | str]]:
    by_family: dict[str, list[float]] = {family: [] for family in FAMILY_ORDER}
    qvalues: dict[str, list[float]] = {family: [] for family in FAMILY_ORDER}
    for row in rows:
        if row.get("contrast") not in {"WT_KO", "WT_NLS"}:
            continue
        family = row.get("family", "")
        if family not in by_family:
            continue
        value = as_float(row.get("median_change"))
        qvalue = as_float(row.get("min_qvalue_bh"))
        if not math.isnan(value):
            by_family[family].append(value)
        if not math.isnan(qvalue):
            qvalues[family].append(qvalue)

    out: dict[str, dict[str, float | str]] = {}
    for family in FAMILY_ORDER:
        values = by_family.get(family, [])
        mean_value = float(np.mean(values)) if values else math.nan
        out[family] = {
            "mean_wt_vs_perturbation_change": mean_value,
            "state": "WT-high" if mean_value >= 0 else "KO/NLS-high",
            "min_qvalue_bh": min(qvalues.get(family, [])) if qvalues.get(family) else math.nan,
        }
    return out


def global_motif_matrix(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, float]]:
    out: dict[tuple[str, str], dict[str, float]] = {}
    for row in rows:
        family = row.get("family", "")
        set_name = row.get("set_name", "")
        if family not in FAMILY_ORDER or set_name not in dict(GLOBAL_SETS):
            continue
        log2or = as_float(row.get("log2_odds_ratio_haldane"))
        fdr = as_float(row.get("fdr_bh_within_set"))
        out[(family, set_name)] = {"log2or": log2or, "fdr": fdr}
    return out


def build_rows(
    global_rows: list[dict[str, str]],
    tobias_rows: list[dict[str, str]],
    promoter_rows: list[dict[str, str]],
    tss20_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    global_lookup = global_motif_matrix(global_rows)
    tobias_lookup = tobias_mean_changes(tobias_rows)
    promoter_hits = indexed_summary(promoter_rows)
    tss20_hits = indexed_summary(tss20_rows)

    rows: list[dict[str, object]] = []
    for family in FAMILY_ORDER:
        row: dict[str, object] = {
            "family": family,
            "tobias_mean_wt_vs_perturbation_change": tobias_lookup[family]["mean_wt_vs_perturbation_change"],
            "tobias_state": tobias_lookup[family]["state"],
            "tobias_min_qvalue_bh": tobias_lookup[family]["min_qvalue_bh"],
            "promoter_target_genes_with_hit": promoter_hits.get(family, 0),
            "tss20kb_target_genes_with_hit": tss20_hits.get(family, 0),
        }
        for set_name, _label in GLOBAL_SETS:
            entry = global_lookup.get((family, set_name), {"log2or": math.nan, "fdr": math.nan})
            row[f"{set_name}_log2OR"] = entry["log2or"]
            row[f"{set_name}_fdr"] = entry["fdr"]
            row[f"{set_name}_significant_positive"] = (
                not math.isnan(float(entry["log2or"]))
                and not math.isnan(float(entry["fdr"]))
                and float(entry["fdr"]) < 0.05
                and float(entry["log2or"]) > 0
            )
        rows.append(row)
    return rows


def plot_evidence(rows: list[dict[str, object]], out_prefix: Path, target_mode: str = "promoter_tss20") -> None:
    families = [str(row["family"]) for row in rows]
    y = np.arange(len(families))

    fig = plt.figure(figsize=(13.2, 8.2), constrained_layout=False)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.35, 1.1])
    ax_fp = fig.add_subplot(gs[0, 0])
    ax_global = fig.add_subplot(gs[0, 1], sharey=ax_fp)
    ax_target = fig.add_subplot(gs[0, 2], sharey=ax_fp)

    changes = np.array([float(row["tobias_mean_wt_vs_perturbation_change"]) for row in rows])
    colors = np.where(changes >= 0, "#2c7fb8", "#d95f02")
    ax_fp.barh(y, changes, color=colors, alpha=0.86, edgecolor="white", linewidth=0.7)
    ax_fp.axvline(0, color="#333333", linewidth=0.9)
    ax_fp.set_yticks(y)
    ax_fp.set_yticklabels(families, fontsize=9)
    ax_fp.invert_yaxis()
    ax_fp.set_xlabel("Mean TOBIAS change\nWT vs KO/NLS")
    ax_fp.set_title("A. Footprinting direction", loc="left", fontsize=11, fontweight="bold")
    ax_fp.grid(axis="x", color="#e5e5e5", linewidth=0.7)
    ax_fp.set_xlim(min(-0.16, np.nanmin(changes) - 0.03), max(0.17, np.nanmax(changes) + 0.03))
    ax_fp.text(0.98, 0.02, "WT-high", transform=ax_fp.transAxes, ha="right", va="bottom", fontsize=8, color="#2c7fb8")
    ax_fp.text(0.02, 0.02, "KO/NLS-high", transform=ax_fp.transAxes, ha="left", va="bottom", fontsize=8, color="#d95f02")

    matrix = np.zeros((len(rows), len(GLOBAL_SETS)))
    sig = np.zeros_like(matrix, dtype=bool)
    for i, row in enumerate(rows):
        for j, (set_name, _label) in enumerate(GLOBAL_SETS):
            log2or = float(row[f"{set_name}_log2OR"])
            fdr = float(row[f"{set_name}_fdr"])
            if not math.isnan(log2or) and not math.isnan(fdr) and fdr < 0.05 and log2or > 0:
                matrix[i, j] = log2or
                sig[i, j] = True
    vmax = max(1.6, float(np.nanmax(matrix)))
    im = ax_global.imshow(matrix, cmap="Purples", vmin=0, vmax=vmax, aspect="auto")
    ax_global.set_xticks(np.arange(len(GLOBAL_SETS)))
    ax_global.set_xticklabels([label for _name, label in GLOBAL_SETS], rotation=30, ha="right", fontsize=8.5)
    ax_global.tick_params(axis="y", left=False, labelleft=False)
    ax_global.set_title("B. Global DA peak motif enrichment", loc="left", fontsize=11, fontweight="bold")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            if sig[i, j]:
                ax_global.text(j, i, f"{matrix[i, j]:.1f}", ha="center", va="center", fontsize=7.4, color="#111111")
            else:
                ax_global.text(j, i, "ns", ha="center", va="center", fontsize=6.8, color="#9e9e9e")
    cb = plt.colorbar(im, ax=ax_global, fraction=0.046, pad=0.04)
    cb.ax.set_title("log2 OR\nFDR < 0.05", fontsize=7.4, pad=5)
    cb.ax.tick_params(labelsize=7.2)

    promoter = np.array([float(row["promoter_target_genes_with_hit"]) for row in rows])
    if target_mode == "promoter_only":
        ax_target.barh(y, promoter, height=0.56, color="#636363", alpha=0.88, edgecolor="white", linewidth=0.7)
        for i, pval in enumerate(promoter):
            ax_target.text(min(pval + 0.35, 18.25), i, f"{int(pval)}/18", va="center", ha="left", fontsize=7.6, color="#333333")
        ax_target.set_xlim(0, 19)
        ax_target.set_xticks([0, 6, 12, 18])
        ax_target.set_xlabel("Target genes with promoter motif hit")
        ax_target.set_title("C. Promoter-proximal 18-gene motif coverage", loc="left", fontsize=11, fontweight="bold")
    else:
        tss20 = np.array([float(row["tss20kb_target_genes_with_hit"]) for row in rows])
        for i in range(len(rows)):
            ax_target.plot([promoter[i], tss20[i]], [i, i], color="#bdbdbd", linewidth=1.6, zorder=1)
        ax_target.scatter(promoter, y, s=42, color="#636363", label="Promoter", zorder=3)
        ax_target.scatter(tss20, y, s=48, color="#1b9e77", label="+/-20 kb", zorder=4)
        for i, (pval, tval) in enumerate(zip(promoter, tss20)):
            ax_target.text(18.5, i, f"{int(pval)}/{int(tval)}", va="center", ha="left", fontsize=7.3, color="#333333")
        ax_target.set_xlim(-0.5, 21.2)
        ax_target.set_xticks([0, 6, 12, 18])
        ax_target.set_xlabel("Target genes with motif hit")
        ax_target.set_title("C. 18-gene target-layer motif coverage", loc="left", fontsize=11, fontweight="bold")
        ax_target.legend(frameon=False, fontsize=8, loc="lower right")
        ax_target.text(18.5, -0.8, "P/20k", ha="left", va="center", fontsize=7.2, color="#333333")
    ax_target.tick_params(axis="y", left=False, labelleft=False)
    ax_target.grid(axis="x", color="#e5e5e5", linewidth=0.7)

    fig.subplots_adjust(left=0.08, right=0.98, top=0.88, bottom=0.17, wspace=0.08)
    if target_mode == "promoter_only":
        fig.suptitle("Regulatory evidence synthesis, promoter-proximal target layer", fontsize=15, fontweight="bold", y=0.965)
        caption = (
            "Rows are TF families. Columns summarize pooled footprinting, global DA peak motif enrichment, "
            "and target-gene motif coverage restricted to TSS -1 kb/+100 bp promoter windows."
        )
    else:
        fig.suptitle("Regulatory evidence synthesis, not an inferred GRN", fontsize=15, fontweight="bold", y=0.965)
        caption = (
            "Rows are TF families. Columns summarize evidence layers: pooled footprinting, global DA peak motif enrichment, "
            "and target-layer motif coverage. No TF-to-gene or TF-to-program causality is inferred."
        )
    fig.text(0.01, 0.045, caption, fontsize=8.2, color="#4d4d4d")
    for suffix in (".png", ".pdf"):
        fig.savefig(out_prefix.with_suffix(suffix), dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_readme(outdir: Path) -> None:
    text = """# Regulatory evidence synthesis

This replaces the earlier network-style figure. The previous network representation was too close to an all-to-all graph because many TF-family motifs are broadly represented across the 18 target genes.

The revised panel is an evidence synthesis matrix:

- pooled TOBIAS family-level footprint shifts;
- global DA peak motif enrichment by contrast and direction;
- promoter-proximal and TSS-centered +/-20 kb motif coverage across the 18-gene target layer.

The panel is not a GRN and does not infer TF-to-gene or TF-to-program causality.

The promoter-only version keeps the footprinting and global motif-enrichment layers unchanged, but restricts the target-layer panel to TSS -1 kb/+100 bp promoter windows.
"""
    (outdir / "README.md").write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--global-best", default="results/atac_tfbs/edgeR_no_WT3_KO2/atac_tfbs_enrichment_best_by_family.tsv")
    parser.add_argument(
        "--tobias-family",
        default="results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/summary/candidate_hocomoco_bindetect_family_summary.tsv",
    )
    parser.add_argument("--promoter-summary", default="results/promoter_enrichment/target_promoter_tfbs_family_summary.tsv")
    parser.add_argument("--tss20-summary", default="results/target_regulatory_neighborhood_20kb/target_tss20kb_family_summary.tsv")
    parser.add_argument("--outdir", default="results/regulatory_synthesis_network")
    parser.add_argument("--promoter-only", action="store_true", help="Write a promoter-only target-layer version of the evidence panel.")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = build_rows(
        read_tsv(Path(args.global_best)),
        read_tsv(Path(args.tobias_family)),
        read_tsv(Path(args.promoter_summary)),
        read_tsv(Path(args.tss20_summary)),
    )
    fields = [
        "family",
        "tobias_mean_wt_vs_perturbation_change",
        "tobias_state",
        "tobias_min_qvalue_bh",
        "promoter_target_genes_with_hit",
    ]
    if not args.promoter_only:
        fields.append("tss20kb_target_genes_with_hit")
    for set_name, _label in GLOBAL_SETS:
        fields.extend([f"{set_name}_log2OR", f"{set_name}_fdr", f"{set_name}_significant_positive"])
    if args.promoter_only:
        write_tsv(outdir / "regulatory_evidence_synthesis_promoter_only.tsv", rows, fields)
        plot_evidence(rows, outdir / "regulatory_synthesis_network_promoter_only", target_mode="promoter_only")
        plot_evidence(rows, outdir / "regulatory_evidence_synthesis_promoter_only", target_mode="promoter_only")
    else:
        write_tsv(outdir / "regulatory_evidence_synthesis.tsv", rows, fields)
        plot_evidence(rows, outdir / "regulatory_synthesis_network")
        plot_evidence(rows, outdir / "regulatory_evidence_synthesis")
    write_readme(outdir)
    print(f"Wrote regulatory evidence synthesis to {outdir}")


if __name__ == "__main__":
    main()
