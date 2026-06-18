#!/usr/bin/env python3
"""Plot genome-wide ATAC motif validation for KO/NLS versus WT."""

from __future__ import annotations

import argparse
import csv
import math
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="pg_mplconfig_"))
os.environ.setdefault("XDG_CACHE_HOME", tempfile.mkdtemp(prefix="pg_xdg_cache_"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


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

CONTRASTS = [
    ("KO_vs_WT", "KO vs WT"),
    ("NLS_vs_WT", "NLS vs WT"),
]

DIRECTIONS = [
    ("gain", "gain/open"),
    ("loss", "loss/closed"),
]


def as_float(value: object) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def format_n(value: object) -> str:
    try:
        return f"{int(float(value)):,}"
    except (TypeError, ValueError):
        return "NA"


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_global_rows(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df = df[df["set_name"].astype(str).str.startswith("global_")].copy()
    df = df[df["contrast"].isin([contrast for contrast, _label in CONTRASTS])]
    df = df[df["direction"].isin([direction for direction, _label in DIRECTIONS])]
    df = df[df["family"].isin(FAMILY_ORDER)]
    return df


def compact_rows(df: pd.DataFrame) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for contrast, _contrast_label in CONTRASTS:
        for direction, _direction_label in DIRECTIONS:
            set_name = f"global_{contrast}_{direction}"
            subset = df[df["set_name"] == set_name]
            for family in FAMILY_ORDER:
                hit = subset[subset["family"] == family]
                if hit.empty:
                    continue
                row = hit.iloc[0].to_dict()
                log2or = as_float(row.get("log2_odds_ratio_haldane"))
                fdr = as_float(row.get("fdr_bh_within_set"))
                rows.append(
                    {
                        "contrast": contrast,
                        "direction": direction,
                        "set_name": set_name,
                        "family": family,
                        "motif_id": row.get("motif_id", ""),
                        "motif_name": row.get("motif_name", ""),
                        "hocomoco_cluster_id": row.get("hocomoco_cluster_id", ""),
                        "hocomoco_representative_gene": row.get("hocomoco_representative_gene", ""),
                        "target_hits": row.get("target_hits", ""),
                        "target_total": row.get("target_total", ""),
                        "background_hits": row.get("background_hits", ""),
                        "background_total": row.get("background_total", ""),
                        "log2_odds_ratio_haldane": log2or,
                        "fdr_bh_within_set": fdr,
                        "significant_positive": (
                            not math.isnan(log2or)
                            and not math.isnan(fdr)
                            and log2or > 0
                            and fdr < 0.05
                        ),
                    }
                )
    return rows


def plot_validation(rows: list[dict[str, object]], out_pdf: Path) -> None:
    lookup = {(row["contrast"], row["direction"], row["family"]): row for row in rows}
    y = np.arange(len(FAMILY_ORDER))
    sig_values = [
        as_float(row["log2_odds_ratio_haldane"])
        for row in rows
        if bool(row["significant_positive"])
    ]
    vmax = max(1.8, max(sig_values) if sig_values else 1.0)

    fig = plt.figure(figsize=(8.5, 4.5), constrained_layout=False)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.055], wspace=0.14)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
    cax = fig.add_subplot(gs[0, 2])

    im = None
    for ax_index, (ax, (contrast, contrast_label)) in enumerate(zip(axes, CONTRASTS, strict=True)):
        matrix = np.zeros((len(FAMILY_ORDER), len(DIRECTIONS)))
        sig = np.zeros_like(matrix, dtype=bool)
        target_totals: list[str] = []
        for j, (direction, _direction_label) in enumerate(DIRECTIONS):
            totals = []
            for i, family in enumerate(FAMILY_ORDER):
                row = lookup.get((contrast, direction, family))
                if row is None:
                    continue
                if bool(row["significant_positive"]):
                    matrix[i, j] = as_float(row["log2_odds_ratio_haldane"])
                    sig[i, j] = True
                totals.append(row.get("target_total", ""))
            target_totals.append(format_n(totals[0]) if totals else "NA")

        im = ax.imshow(matrix, cmap="Purples", vmin=0, vmax=vmax, aspect="auto")
        ax.set_title(contrast_label, fontsize=11, fontweight="bold")
        ax.set_xticks(np.arange(len(DIRECTIONS)))
        ax.set_xticklabels(
            [
                f"{direction_label}\nn={target_total}"
                for (_direction, direction_label), target_total in zip(DIRECTIONS, target_totals, strict=True)
            ],
            fontsize=8,
        )
        ax.set_yticks(y)
        ax.set_yticklabels(FAMILY_ORDER, fontsize=8.5)
        if ax_index > 0:
            ax.tick_params(axis="y", left=False, labelleft=False)
        ax.set_yticks(y - 0.5, minor=True)
        ax.grid(which="minor", axis="y", color="white", linewidth=0.8)
        ax.tick_params(axis="y", length=0)
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                label = f"{matrix[i, j]:.1f}" if sig[i, j] else "ns"
                color = "white" if sig[i, j] and matrix[i, j] > 1.25 else "#111111"
                if not sig[i, j]:
                    color = "#8f8f8f"
                ax.text(j, i, label, ha="center", va="center", fontsize=7.2, color=color)

    assert im is not None
    cb = fig.colorbar(im, cax=cax)
    cb.ax.set_title("log2 OR\nFDR < 0.05", fontsize=7.5, pad=5)
    cb.ax.tick_params(labelsize=7.2)

    fig.suptitle("Genome-wide ATAC motif validation", fontsize=14, fontweight="bold", y=0.985)
    fig.text(
        0.02,
        0.035,
        "HOCOMOCO matched-background motif enrichment in genome-wide differential ATAC peak sets. "
        "Cells show positive enrichment passing FDR < 0.05; ns, not significant or not positively enriched.",
        fontsize=8,
        color="#4d4d4d",
    )
    fig.subplots_adjust(left=0.12, right=0.93, top=0.85, bottom=0.22)
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)


def write_readme(outdir: Path, source: Path) -> None:
    text = f"""# Genome-wide ATAC motif validation

This figure summarizes HOCOMOCO matched-background motif enrichment in genome-wide
differential ATAC peak sets for KO vs WT and NLS vs WT.

Rows are TF families. Each contrast is split into gain/open and loss/closed
differential ATAC peak sets. Cells show the best HOCOMOCO representative motif
per family and peak set when enrichment is positive and passes FDR < 0.05.

Input table:
`{source}`

Outputs:

- `genomewide_atac_validation_KO_vs_WT_NLS_vs_WT.pdf`
- `genomewide_atac_validation_by_family.tsv`
"""
    (outdir / "README.md").write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default=(
            "results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/"
            "matched_motif_enrichment_collapsed_best_by_family.tsv"
        ),
    )
    parser.add_argument("--outdir", default="results/genomewide_atac_validation")
    args = parser.parse_args()

    source = Path(args.input)
    outdir = Path(args.outdir)
    rows = compact_rows(load_global_rows(source))
    fields = [
        "contrast",
        "direction",
        "set_name",
        "family",
        "motif_id",
        "motif_name",
        "hocomoco_cluster_id",
        "hocomoco_representative_gene",
        "target_hits",
        "target_total",
        "background_hits",
        "background_total",
        "log2_odds_ratio_haldane",
        "fdr_bh_within_set",
        "significant_positive",
    ]
    write_tsv(outdir / "genomewide_atac_validation_by_family.tsv", rows, fields)
    plot_validation(rows, outdir / "genomewide_atac_validation_KO_vs_WT_NLS_vs_WT.pdf")
    write_readme(outdir, source)
    print(f"Wrote genome-wide ATAC validation to {outdir}")


if __name__ == "__main__":
    main()
