#!/usr/bin/env python3
"""Summarize TOBIAS BINDetect motif-level results by candidate TF family."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


CONTRASTS = [
    ("WT_KO", "WT / KO"),
    ("WT_NLS", "WT / NLS"),
    ("KO_NLS", "KO / NLS"),
]

FAMILY_COLORS = {
    "AP-1": "#d95f02",
    "CDX": "#1b9e77",
    "HAND": "#7570b3",
    "KLF/SP": "#666666",
    "MEF2": "#e7298a",
    "PAX": "#66a61e",
    "RUNX": "#e6ab02",
    "SMAD": "#a6761d",
    "SRF": "#1f78b4",
    "STAT": "#6a3d9a",
    "T-box": "#b15928",
    "TEAD/YAP": "#17becf",
    "Other": "#999999",
}


def bh_adjust(values: pd.Series) -> pd.Series:
    """Benjamini-Hochberg adjustment that preserves the input index."""
    pvals = values.astype(float).fillna(1.0).clip(lower=0, upper=1)
    ordered = pvals.sort_values()
    n = len(ordered)
    ranks = np.arange(1, n + 1, dtype=float)
    adjusted = ordered.to_numpy() * n / ranks
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    return pd.Series(adjusted, index=ordered.index).reindex(values.index)


def read_results(path: Path, manifest: Path) -> pd.DataFrame:
    results = pd.read_csv(path, sep="\t")
    motifs = pd.read_csv(manifest, sep="\t")
    annotated = results.merge(motifs, on="motif_id", how="left")
    annotated["family"] = annotated["family"].fillna("Other")
    annotated["motif_gene"] = annotated["motif_id"].str.split(".", n=1).str[0]

    for contrast, _ in CONTRASTS:
        annotated[f"{contrast}_qvalue_bh"] = bh_adjust(annotated[f"{contrast}_pvalue"])
        q = annotated[f"{contrast}_qvalue_bh"].replace(0, np.nextafter(0, 1))
        annotated[f"{contrast}_neg_log10_q"] = -np.log10(q)

    return annotated


def family_summary(annotated: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for contrast, label in CONTRASTS:
        change_col = f"{contrast}_change"
        q_col = f"{contrast}_qvalue_bh"
        p_col = f"{contrast}_pvalue"
        for family, group in annotated.groupby("family", sort=True):
            best_idx = group[p_col].astype(float).idxmin()
            best = group.loc[best_idx]
            rows.append(
                {
                    "contrast": contrast,
                    "contrast_label": label,
                    "family": family,
                    "n_motifs": len(group),
                    "median_change": group[change_col].median(),
                    "mean_change": group[change_col].mean(),
                    "min_pvalue": group[p_col].min(),
                    "min_qvalue_bh": group[q_col].min(),
                    "n_q05": int((group[q_col] <= 0.05).sum()),
                    "n_abs_change_ge_0.10": int((group[change_col].abs() >= 0.10).sum()),
                    "best_motif_id": best["motif_id"],
                    "best_motif_gene": best["motif_gene"],
                    "best_motif_change": best[change_col],
                    "best_motif_qvalue_bh": best[q_col],
                }
            )
    return pd.DataFrame(rows)


def plot_motif_volcano(annotated: pd.DataFrame, out_prefix: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4), sharey=True)
    for ax, (contrast, label) in zip(axes, CONTRASTS):
        change_col = f"{contrast}_change"
        y_col = f"{contrast}_neg_log10_q"
        plot_df = annotated.copy()
        plot_df[y_col] = plot_df[y_col].clip(upper=50)
        for family, group in plot_df.groupby("family"):
            ax.scatter(
                group[change_col],
                group[y_col],
                s=22,
                alpha=0.82,
                linewidth=0,
                color=FAMILY_COLORS.get(family, FAMILY_COLORS["Other"]),
                label=family,
            )
        ax.axvline(0, color="#444444", linewidth=0.8)
        ax.axvline(0.10, color="#999999", linewidth=0.7, linestyle=":")
        ax.axvline(-0.10, color="#999999", linewidth=0.7, linestyle=":")
        ax.set_title(label, fontsize=11)
        ax.set_xlabel("TOBIAS binding change")
        ax.grid(axis="y", color="#dddddd", linewidth=0.5)

    axes[0].set_ylabel("-log10 BH q-value (capped at 50)")
    handles, labels = axes[-1].get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    fig.legend(
        by_label.values(),
        by_label.keys(),
        loc="lower center",
        ncol=6,
        frameon=False,
        fontsize=8,
        bbox_to_anchor=(0.5, -0.04),
    )
    fig.suptitle("Filtered HOCOMOCO TOBIAS BINDetect motif shifts", y=1.02, fontsize=13)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.22)
    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_family_summary(summary: pd.DataFrame, out_prefix: Path) -> None:
    families = sorted(summary["family"].unique())
    fig, axes = plt.subplots(1, 3, figsize=(12, 5.4), sharey=True)
    for ax, (contrast, label) in zip(axes, CONTRASTS):
        panel = summary[summary["contrast"] == contrast].set_index("family").reindex(families)
        values = panel["median_change"].astype(float)
        colors = ["#b2182b" if value > 0 else "#2166ac" for value in values]
        y = np.arange(len(families))
        ax.barh(y, values, color=colors, alpha=0.82)
        ax.axvline(0, color="#444444", linewidth=0.8)
        ax.set_title(label, fontsize=11)
        ax.set_xlabel("median motif change")
        ax.grid(axis="x", color="#dddddd", linewidth=0.5)
        for yi, family in enumerate(families):
            n = int(panel.loc[family, "n_motifs"])
            ax.text(
                0.01 if values.loc[family] >= 0 else -0.01,
                yi,
                f"n={n}",
                fontsize=7,
                va="center",
                ha="left" if values.loc[family] >= 0 else "right",
                color="#222222",
            )
    axes[0].set_yticks(np.arange(len(families)))
    axes[0].set_yticklabels(families)
    fig.suptitle("Filtered TOBIAS footprinting collapsed by TF family", y=1.02, fontsize=13)
    fig.tight_layout()
    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def write_top_hits(annotated: pd.DataFrame, out: Path, top_n: int = 12) -> None:
    rows = []
    for contrast, label in CONTRASTS:
        change_col = f"{contrast}_change"
        q_col = f"{contrast}_qvalue_bh"
        rank = annotated.assign(abs_change=annotated[change_col].abs()).sort_values(
            ["abs_change", q_col], ascending=[False, True]
        )
        subset = rank.head(top_n).copy()
        subset.insert(0, "contrast", contrast)
        subset.insert(1, "contrast_label", label)
        rows.append(
            subset[
                [
                    "contrast",
                    "contrast_label",
                    "motif_id",
                    "motif_gene",
                    "family",
                    "total_tfbs",
                    f"{contrast}_change",
                    f"{contrast}_pvalue",
                    f"{contrast}_qvalue_bh",
                    "WT_bound",
                    "KO_bound",
                    "NLS_bound",
                ]
            ]
        )
    pd.concat(rows, ignore_index=True).to_csv(out, sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True)
    parser.add_argument("--manifest", default="resources/H14CORE_candidate_mechanism_motifs.tsv")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    annotated = read_results(Path(args.results), Path(args.manifest))
    summary = family_summary(annotated)

    annotated.to_csv(outdir / "candidate_hocomoco_bindetect_motif_summary.tsv", sep="\t", index=False)
    summary.to_csv(outdir / "candidate_hocomoco_bindetect_family_summary.tsv", sep="\t", index=False)
    write_top_hits(annotated, outdir / "candidate_hocomoco_bindetect_top_motif_shifts.tsv")

    plot_motif_volcano(annotated, outdir / "candidate_hocomoco_bindetect_motif_volcano")
    plot_family_summary(summary, outdir / "candidate_hocomoco_bindetect_family_summary")

    print(f"Wrote TOBIAS summary tables and figures to {outdir}")


if __name__ == "__main__":
    main()
