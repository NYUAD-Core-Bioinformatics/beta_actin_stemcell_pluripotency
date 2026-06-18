#!/usr/bin/env python3
"""Compose refined PDF-only main and sensitivity figure sets."""

from __future__ import annotations

import csv
import math
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path

TMP_CACHE = Path(tempfile.gettempdir()) / "pg_figure_cache"
TMP_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(TMP_CACHE / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(TMP_CACHE / "xdg"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageChops, ImageDraw, ImageFont


OUTDIR = Path("results/main_figure_set")


@dataclass(frozen=True)
class Panel:
    label: str
    title: str
    source_png: Path
    source_pdf: Path
    role: str
    crop: tuple[int, int, int, int] | None = None


MAIN_PANELS = [
    Panel(
        "1",
        "18-gene proximal promoter motif grammar",
        Path("results/promoter_enrichment/target_promoter_tfbs_occurrence_threshold090.png"),
        Path("results/promoter_enrichment/target_promoter_tfbs_occurrence_threshold090.pdf"),
        "A priori TF-family motif occurrence across proximal promoters",
        (0, 220, 4160, 2020),
    ),
]


SENSITIVITY_PANELS = [
    Panel(
        "S1",
        "20 kb linked ATAC peak motif occurrence",
        Path("results/target_regulatory_neighborhood_20kb/target_tss20kb_sensitivity.png"),
        Path("results/target_regulatory_neighborhood_20kb/target_tss20kb_sensitivity.pdf"),
        "Subpanel C from the TSS-centered +/-20 kb sensitivity figure",
        (0, 1570, 2240, 2920),
    ),
    Panel(
        "S2",
        "Promoter versus 20 kb motif coverage",
        Path("results/target_regulatory_neighborhood_20kb/target_tss20kb_sensitivity.png"),
        Path("results/target_regulatory_neighborhood_20kb/target_tss20kb_sensitivity.pdf"),
        "Subpanel D from the TSS-centered +/-20 kb sensitivity figure",
        (2250, 1570, 4232, 2920),
    ),
]


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ]
    for path in candidates:
        try:
            return ImageFont.truetype(path, size=size)
        except OSError:
            continue
    return ImageFont.load_default()


FONT_TITLE = font(92, bold=True)
FONT_SUBTITLE = font(42)
FONT_PANEL = font(52, bold=True)
FONT_FOOT = font(30)
FONT_A4_TITLE = font(48, bold=True)
FONT_A4_SUBTITLE = font(22)
FONT_A4_PANEL = font(25, bold=True)
SYNTHESIS_TSV = Path("results/regulatory_synthesis_network/regulatory_evidence_synthesis_promoter_only.tsv")
FOOTPRINT_TSV = Path("results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/summary/candidate_hocomoco_bindetect_family_summary.tsv")
DISTAL_SUMMARY_TSV = Path("results/target_regulatory_neighborhood_20kb/target_tss20kb_family_summary.tsv")
REGIONAL_FOOTPRINT_TSV = Path(
    "results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/regional_target_summaries/"
    "regional_candidate_hocomoco_family_summary.tsv"
)
GLOBAL_ATAC_VALIDATION_TSV = Path("results/genomewide_atac_validation/genomewide_atac_validation_by_family.tsv")
REGIONAL_FOOTPRINT_ABS_MAX = 0.8


def text_size(draw: ImageDraw.ImageDraw, text: str, selected_font: ImageFont.ImageFont) -> tuple[int, int]:
    box = draw.textbbox((0, 0), text, font=selected_font)
    return box[2] - box[0], box[3] - box[1]


def source_image(panel: Panel) -> Image.Image:
    image = Image.open(panel.source_png).convert("RGB")
    if panel.crop:
        image = image.crop(panel.crop)
    return image


def trim_white(image: Image.Image, threshold: int = 8, padding: int = 6) -> Image.Image:
    """Remove white margins introduced by source figure canvases."""
    image = image.convert("RGB")
    bg = Image.new("RGB", image.size, "white")
    diff = ImageChops.difference(image, bg).convert("L")
    mask = diff.point(lambda value: 255 if value > threshold else 0)
    bbox = mask.getbbox()
    if bbox is None:
        return image
    left, top, right, bottom = bbox
    left = max(0, left - padding)
    top = max(0, top - padding)
    right = min(image.width, right + padding)
    bottom = min(image.height, bottom + padding)
    return image.crop((left, top, right, bottom))


def as_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def format_count(value: object) -> str:
    try:
        return f"{int(float(value)):,}"
    except (TypeError, ValueError):
        return "NA"


def read_synthesis_rows() -> list[dict[str, str]]:
    with SYNTHESIS_TSV.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_global_atac_validation_rows() -> list[dict[str, str]]:
    with GLOBAL_ATAC_VALIDATION_TSV.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_footprint_lookup() -> dict[str, dict[str, float]]:
    lookup: dict[str, dict[str, float]] = {}
    with FOOTPRINT_TSV.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["contrast"] not in {"WT_KO", "WT_NLS"}:
                continue
            lookup.setdefault(row["family"], {})[row["contrast"]] = as_float(row["median_change"])
    return lookup


def read_regional_footprint_lookup(region: str) -> dict[str, dict[str, float]]:
    lookup: dict[str, dict[str, float]] = {}
    with REGIONAL_FOOTPRINT_TSV.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["region"] != region:
                continue
            lookup[row["family"]] = {
                "WT_KO": as_float(row["median_motif_WT_KO_log2fc"]),
                "WT_NLS": as_float(row["median_motif_WT_NLS_log2fc"]),
                "n_sites": as_float(row["n_sites"]),
            }
    return lookup


def promoter_coverage(rows: list[dict[str, str]]) -> dict[str, float]:
    return {row["family"]: as_float(row["promoter_target_genes_with_hit"]) for row in rows}


def distal_coverage() -> dict[str, float]:
    with DISTAL_SUMMARY_TSV.open() as handle:
        return {
            row["family"]: as_float(row["genes_with_any_hit"])
            for row in csv.DictReader(handle, delimiter="\t")
        }


def regional_coverage(region: str) -> dict[str, float]:
    coverage: dict[str, float] = {}
    with REGIONAL_FOOTPRINT_TSV.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["region"] == region:
                coverage[row["family"]] = as_float(row["target_genes_with_hit"])
    return coverage


def build_coverage_synthesis_image(
    coverage_by_family: dict[str, float],
    footprint_lookup: dict[str, dict[str, float]],
    coverage_title: str,
    coverage_xlabel: str,
    footprint_colorbar_title: str,
    tmp_stem: str,
    footprint_abs_max: float | None = None,
) -> Image.Image:
    rows = read_synthesis_rows()
    families = [row["family"] for row in rows]
    y = np.arange(len(rows))

    fig = plt.figure(figsize=(11.8, 3.9), constrained_layout=False)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.7])
    ax_fp = fig.add_subplot(gs[0, 0])
    ax_prom = fig.add_subplot(gs[0, 1], sharey=ax_fp)

    fp_matrix = np.array(
        [
            [
                footprint_lookup.get(row["family"], {}).get("WT_KO", math.nan),
                footprint_lookup.get(row["family"], {}).get("WT_NLS", math.nan),
            ]
            for row in rows
        ]
    )
    fp_max = footprint_abs_max if footprint_abs_max is not None else max(0.18, float(np.nanmax(np.abs(fp_matrix))))
    fp_im = ax_fp.imshow(fp_matrix, cmap="RdBu", vmin=-fp_max, vmax=fp_max, aspect="auto")
    ax_fp.set_yticks(y)
    ax_fp.set_yticklabels(families, fontsize=8)
    ax_fp.set_xticks([0, 1])
    ax_fp.set_xticklabels(["WT/KO", "WT/NLS"], rotation=30, ha="right", fontsize=7.5)
    ax_fp.set_title("Footprinting direction", loc="left", fontsize=10.5, fontweight="bold")
    ax_fp.set_yticks(y - 0.5, minor=True)
    ax_fp.grid(which="minor", axis="y", color="white", linewidth=0.7)
    for i in range(fp_matrix.shape[0]):
        for j in range(fp_matrix.shape[1]):
            value = fp_matrix[i, j]
            ax_fp.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=6.5, color="#111111")
    cb_fp = plt.colorbar(fp_im, ax=ax_fp, fraction=0.055, pad=0.035)
    cb_fp.ax.set_title(footprint_colorbar_title, fontsize=6.5, pad=4)
    cb_fp.ax.tick_params(labelsize=6.5)

    coverage = np.array([coverage_by_family.get(row["family"], math.nan) for row in rows])
    ax_prom.barh(y, coverage, height=0.56, color="#6f6f6f", edgecolor="white", linewidth=0.7)
    ax_prom.set_xlim(0, 19)
    ax_prom.set_xticks([0, 6, 12, 18])
    ax_prom.tick_params(axis="y", left=False, labelleft=False)
    ax_prom.tick_params(axis="x", labelsize=7.5)
    ax_prom.grid(axis="x", color="#e5e5e5", linewidth=0.6)
    for boundary in np.arange(-0.5, len(rows) + 0.5, 1):
        ax_prom.axhline(boundary, color="#f0f0f0", linewidth=0.7, zorder=0)
    ax_prom.set_xlabel(coverage_xlabel, fontsize=8)
    ax_prom.set_title(coverage_title, loc="left", fontsize=10.5, fontweight="bold")
    for i, value in enumerate(coverage):
        ax_prom.text(min(value + 0.35, 18.25), i, f"{int(value)}/18", va="center", ha="left", fontsize=7.2)

    fig.subplots_adjust(left=0.095, right=0.98, top=0.9, bottom=0.21, wspace=0.16)

    tmp = Path(tempfile.gettempdir()) / f"{tmp_stem}.png"
    fig.savefig(tmp, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return Image.open(tmp).convert("RGB")


def build_promoter_synthesis_image() -> Image.Image:
    return build_coverage_synthesis_image(
        regional_coverage("promoter"),
        read_regional_footprint_lookup("promoter"),
        "Promoter target coverage",
        "Target genes with promoter HOCOMOCO motif site",
        "regional\nsite\nlog2FC",
        "promoter_centered_synthesis_no_subpanels",
        REGIONAL_FOOTPRINT_ABS_MAX,
    )


def build_distal_synthesis_image() -> Image.Image:
    return build_coverage_synthesis_image(
        regional_coverage("tss20kb_nonpromoter"),
        read_regional_footprint_lookup("tss20kb_nonpromoter"),
        "20 kb non-promoter target coverage",
        "Target genes with non-promoter 20 kb HOCOMOCO motif site",
        "regional\nsite\nlog2FC",
        "distal_centered_synthesis_no_subpanels",
        REGIONAL_FOOTPRINT_ABS_MAX,
    )


def build_proximal_distal_synthesis_image() -> Image.Image:
    rows = read_synthesis_rows()
    promoter_footprints = read_regional_footprint_lookup("promoter")
    distal_footprints = read_regional_footprint_lookup("tss20kb_nonpromoter")
    families = [row["family"] for row in rows]
    y = np.arange(len(rows))
    proximal = regional_coverage("promoter")
    distal = regional_coverage("tss20kb_nonpromoter")

    fig = plt.figure(figsize=(11.8, 3.9), constrained_layout=False)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.75])
    ax_fp = fig.add_subplot(gs[0, 0])
    ax_cov = fig.add_subplot(gs[0, 1], sharey=ax_fp)

    fp_matrix = np.array(
        [
            [
                promoter_footprints.get(row["family"], {}).get("WT_KO", math.nan),
                promoter_footprints.get(row["family"], {}).get("WT_NLS", math.nan),
                distal_footprints.get(row["family"], {}).get("WT_KO", math.nan),
                distal_footprints.get(row["family"], {}).get("WT_NLS", math.nan),
            ]
            for row in rows
        ]
    )
    fp_max = REGIONAL_FOOTPRINT_ABS_MAX
    fp_im = ax_fp.imshow(fp_matrix, cmap="RdBu", vmin=-fp_max, vmax=fp_max, aspect="auto")
    ax_fp.set_yticks(y)
    ax_fp.set_yticklabels(families, fontsize=8)
    ax_fp.set_xticks([0, 1, 2, 3])
    ax_fp.set_xticklabels(["Prom\nWT/KO", "Prom\nWT/NLS", "20 kb\nWT/KO", "20 kb\nWT/NLS"], fontsize=7.2)
    ax_fp.set_title("Regional footprint-score direction", loc="left", fontsize=10.5, fontweight="bold")
    ax_fp.set_yticks(y - 0.5, minor=True)
    ax_fp.grid(which="minor", axis="y", color="white", linewidth=0.7)
    for i in range(fp_matrix.shape[0]):
        for j in range(fp_matrix.shape[1]):
            ax_fp.text(j, i, f"{fp_matrix[i, j]:.2f}", ha="center", va="center", fontsize=6.5, color="#111111")
    cb_fp = plt.colorbar(fp_im, ax=ax_fp, fraction=0.055, pad=0.035)
    cb_fp.ax.set_title("regional\nsite\nlog2FC", fontsize=6.5, pad=4)
    cb_fp.ax.tick_params(labelsize=6.5)

    proximal_values = np.array([proximal.get(row["family"], math.nan) for row in rows])
    distal_values = np.array([distal.get(row["family"], math.nan) for row in rows])
    bar_h = 0.34
    ax_cov.barh(y - bar_h / 2, proximal_values, height=bar_h, color="#626262", label="Promoter", edgecolor="white", linewidth=0.6)
    ax_cov.barh(
        y + bar_h / 2,
        distal_values,
        height=bar_h,
        color="#4d8fb8",
        label="20 kb non-promoter",
        edgecolor="white",
        linewidth=0.6,
    )
    ax_cov.set_xlim(0, 19)
    ax_cov.set_xticks([0, 6, 12, 18])
    ax_cov.tick_params(axis="y", left=False, labelleft=False)
    ax_cov.tick_params(axis="x", labelsize=7.5)
    ax_cov.grid(axis="x", color="#e5e5e5", linewidth=0.6)
    for boundary in np.arange(-0.5, len(rows) + 0.5, 1):
        ax_cov.axhline(boundary, color="#f0f0f0", linewidth=0.7, zorder=0)
    ax_cov.set_xlabel("Target genes with regional HOCOMOCO motif site", fontsize=8)
    ax_cov.set_title("Proximal plus non-promoter 20 kb coverage", loc="left", fontsize=10.5, fontweight="bold")
    ax_cov.legend(
        loc="upper right",
        bbox_to_anchor=(1.0, 1.14),
        ncol=2,
        frameon=False,
        fontsize=7.5,
        handlelength=1.3,
        columnspacing=1.2,
    )
    for i, (p_value, d_value) in enumerate(zip(proximal_values, distal_values, strict=True)):
        ax_cov.text(min(p_value + 0.35, 18.25), i - bar_h / 2, f"{int(p_value)}", va="center", ha="left", fontsize=6.8)
        ax_cov.text(min(d_value + 0.35, 18.25), i + bar_h / 2, f"{int(d_value)}", va="center", ha="left", fontsize=6.8)

    fig.subplots_adjust(left=0.095, right=0.98, top=0.9, bottom=0.21, wspace=0.16)

    tmp = Path(tempfile.gettempdir()) / "proximal_distal_synthesis_no_subpanels.png"
    fig.savefig(tmp, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return Image.open(tmp).convert("RGB")


def build_global_motif_validation_image() -> Image.Image:
    rows = read_global_atac_validation_rows()
    lookup = {(row["contrast"], row["direction"], row["family"]): row for row in rows}
    families = [row["family"] for row in read_synthesis_rows()]
    y = np.arange(len(families))
    contrasts = [("KO_vs_WT", "KO vs WT"), ("NLS_vs_WT", "NLS vs WT")]
    directions = [("gain", "gain/open"), ("loss", "loss/closed")]
    sig_values = [
        as_float(row["log2_odds_ratio_haldane"])
        for row in rows
        if row.get("significant_positive") == "True"
    ]
    vmax = max(1.8, max(sig_values) if sig_values else 1.0)

    fig = plt.figure(figsize=(9.4, 3.9), constrained_layout=False)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.055], wspace=0.14)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
    cax = fig.add_subplot(gs[0, 2])
    im = None
    for ax_index, (ax, (contrast, contrast_label)) in enumerate(zip(axes, contrasts, strict=True)):
        matrix = np.zeros((len(families), len(directions)))
        sig = np.zeros_like(matrix, dtype=bool)
        totals: list[str] = []
        for j, (direction, _direction_label) in enumerate(directions):
            direction_totals = []
            for i, family in enumerate(families):
                row = lookup.get((contrast, direction, family))
                if row is None:
                    continue
                if row.get("significant_positive") == "True":
                    matrix[i, j] = as_float(row["log2_odds_ratio_haldane"])
                    sig[i, j] = True
                direction_totals.append(row.get("target_total", ""))
            totals.append(format_count(direction_totals[0]) if direction_totals else "NA")

        im = ax.imshow(matrix, cmap="Purples", vmin=0, vmax=vmax, aspect="auto")
        ax.set_title(contrast_label, fontsize=10.5, fontweight="bold")
        ax.set_yticks(y)
        ax.set_yticklabels(families, fontsize=8)
        if ax_index > 0:
            ax.tick_params(axis="y", left=False, labelleft=False)
        ax.set_xticks(np.arange(len(directions)))
        ax.set_xticklabels(
            [
                f"{direction_label}\nn={total}"
                for (_direction, direction_label), total in zip(directions, totals, strict=True)
            ],
            fontsize=7.4,
        )
        ax.set_yticks(y - 0.5, minor=True)
        ax.grid(which="minor", axis="y", color="white", linewidth=0.7)
        ax.tick_params(axis="y", length=0)
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                label = f"{matrix[i, j]:.1f}" if sig[i, j] else "ns"
                color = "white" if sig[i, j] and matrix[i, j] > 1.25 else "#111111"
                if not sig[i, j]:
                    color = "#8f8f8f"
                ax.text(j, i, label, ha="center", va="center", fontsize=6.8, color=color)

    cb = plt.colorbar(im, cax=cax)
    cb.ax.set_title("log2 OR\nFDR < 0.05", fontsize=7.0, pad=5)
    cb.ax.tick_params(labelsize=6.8)

    fig.subplots_adjust(left=0.105, right=0.94, top=0.88, bottom=0.24)

    tmp = Path(tempfile.gettempdir()) / "genomewide_atac_motif_validation.png"
    fig.savefig(tmp, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return Image.open(tmp).convert("RGB")

def paste_contained(canvas: Image.Image, panel: Panel, box: tuple[int, int, int, int], valign: str = "middle") -> None:
    x, y, w, h = box
    image = trim_white(source_image(panel))
    image.thumbnail((w, h), Image.Resampling.LANCZOS)
    px = x + (w - image.width) // 2
    py = y if valign == "top" else y + (h - image.height) // 2
    canvas.paste(Image.new("RGB", (w, h), "white"), (x, y))
    canvas.paste(image, (px, py))


def paste_image_contained(canvas: Image.Image, image: Image.Image, box: tuple[int, int, int, int], valign: str = "middle") -> None:
    x, y, w, h = box
    image = trim_white(image.copy())
    image.thumbnail((w, h), Image.Resampling.LANCZOS)
    px = x + (w - image.width) // 2
    py = y if valign == "top" else y + (h - image.height) // 2
    canvas.paste(Image.new("RGB", (w, h), "white"), (x, y))
    canvas.paste(image, (px, py))


def draw_header(draw: ImageDraw.ImageDraw, width: int, title: str, subtitle: str) -> None:
    tw, _ = text_size(draw, title, FONT_TITLE)
    draw.text(((width - tw) // 2, 52), title, fill="#111111", font=FONT_TITLE)
    sw, _ = text_size(draw, subtitle, FONT_SUBTITLE)
    draw.text(((width - sw) // 2, 165), subtitle, fill="#4d4d4d", font=FONT_SUBTITLE)


def draw_panel_title(draw: ImageDraw.ImageDraw, x: int, y: int, panel: Panel) -> None:
    draw.text((x, y), f"{panel.label}. {panel.title}", fill="#111111", font=FONT_PANEL)


def save_pdf(canvas: Image.Image, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(path, resolution=300.0)


def build_a4_stack(
    rows: list[tuple[str, Panel | tuple[str, object], int]],
    title: str,
    subtitle: str,
    output_pdf: str,
) -> None:
    width = 2480
    height = 3508
    margin = 50
    gap = 18
    header_h = 116
    title_h = 30
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    tw, _ = text_size(draw, title, FONT_A4_TITLE)
    sw, _ = text_size(draw, subtitle, FONT_A4_SUBTITLE)
    draw.text(((width - tw) // 2, 22), title, fill="#111111", font=FONT_A4_TITLE)
    draw.text(((width - sw) // 2, 76), subtitle, fill="#4d4d4d", font=FONT_A4_SUBTITLE)

    content_w = width - 2 * margin
    y = header_h
    for row_kind, item, row_h in rows:
        if row_kind == "panel":
            panel = item
            draw.text((margin, y), f"{panel.label}. {panel.title}", fill="#111111", font=FONT_A4_PANEL)
            paste_contained(canvas, panel, (margin, y + title_h, content_w, row_h - title_h), valign="top")
        else:
            title, image_builder = item
            draw.text((margin, y), title, fill="#111111", font=FONT_A4_PANEL)
            paste_image_contained(canvas, image_builder(), (margin, y + title_h, content_w, row_h - title_h), valign="top")
        y += row_h + gap

    save_pdf(canvas, OUTDIR / output_pdf)


def build_main() -> None:
    build_a4_stack(
        [
            ("panel", MAIN_PANELS[0], 1160),
            ("image", ("2. Promoter-restricted regional evidence synthesis", build_promoter_synthesis_image), 1040),
            ("image", ("3. Genome-wide ATAC motif validation", build_global_motif_validation_image), 1100),
        ],
        "Essential regulatory evidence for the 18-gene program",
        "Promoter-proximal motif evidence followed by genome-wide motif validation",
        "main_figure_set_refined.pdf",
    )


def build_distal_matched_version() -> None:
    build_a4_stack(
        [
            ("panel", MAIN_PANELS[0], 1160),
            ("image", ("2. Promoter-restricted regional evidence synthesis", build_promoter_synthesis_image), 1040),
            ("image", ("3. Non-promoter 20 kb regional evidence synthesis", build_distal_synthesis_image), 1100),
        ],
        "Proximal and distal regulatory evidence for the 18-gene program",
        "Promoter and non-promoter 20 kb panels use separately stratified regional footprint-score summaries",
        "main_figure_set_distal_matched.pdf",
    )


def build_proximal_distal_combined_version() -> None:
    build_a4_stack(
        [
            ("panel", MAIN_PANELS[0], 1160),
            ("image", ("2. Proximal plus distal regulatory evidence synthesis", build_proximal_distal_synthesis_image), 1040),
            ("image", ("3. Genome-wide ATAC motif validation", build_global_motif_validation_image), 1100),
        ],
        "Proximal, distal, and genome-wide regulatory evidence",
        "Regional footprint-score summaries and target coverage summarized beside genome-wide motif validation",
        "main_figure_set_proximal_distal_combined.pdf",
    )


def build_sensitivity() -> None:
    width = 7600
    height = 2600
    margin = 220
    gap = 180
    header_h = 250
    title_h = 86
    footer_h = 100
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    draw_header(
        draw,
        width,
        "Target-neighborhood sensitivity analysis",
        "TSS-centered +/-20 kb linked ATAC peaks as a companion to the promoter-only main figure",
    )

    col_w = (width - 2 * margin - gap) // 2
    panel_h = height - header_h - footer_h
    for panel, x in [(SENSITIVITY_PANELS[0], margin), (SENSITIVITY_PANELS[1], margin + col_w + gap)]:
        draw_panel_title(draw, x, header_h, panel)
        paste_contained(canvas, panel, (x, header_h + title_h, col_w, panel_h - title_h), valign="top")

    footer = (
        "Use as supplementary support: these panels test whether the promoter-family model persists when target assignment is expanded "
        "to local TSS-centered regulatory neighborhoods."
    )
    draw.text((margin, height - footer_h + 20), footer, fill="#4d4d4d", font=FONT_FOOT)
    save_pdf(canvas, OUTDIR / "main_figure_set_20kb_sensitivity_addon.pdf")


def write_manifest() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    with (OUTDIR / "source_figures.tsv").open("w", newline="") as handle:
        fields = ["set", "panel", "title", "role", "source_pdf", "crop_pixels_from_png"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerow(
            {
                "set": "main",
                "panel": "1",
                "title": "18-gene proximal promoter motif grammar",
                "role": "A priori TF-family motif-hit counts across proximal promoters",
                "source_pdf": "results/promoter_enrichment/target_promoter_tfbs_occurrence_threshold090.pdf",
                "crop_pixels_from_png": "0,220,4160,2020",
            }
        )
        writer.writerow(
            {
                "set": "main",
                "panel": "2",
                "title": "Promoter-restricted regional evidence synthesis",
                "role": "Regional HOCOMOCO motif-site log2 footprint-score ratios and target-gene coverage restricted to promoter-overlapping peaks",
                "source_pdf": "results/regulatory_synthesis_network/regulatory_evidence_synthesis_promoter_only.pdf",
                "crop_pixels_from_png": "rebuilt from results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/regional_target_summaries/regional_candidate_hocomoco_family_summary.tsv",
            }
        )
        writer.writerow(
            {
                "set": "main",
                "panel": "3",
                "title": "Genome-wide ATAC motif validation",
                "role": "HOCOMOCO matched-background motif validation across KO-vs-WT and NLS-vs-WT genome-wide differential ATAC peak sets",
                "source_pdf": "results/genomewide_atac_validation/genomewide_atac_validation_KO_vs_WT_NLS_vs_WT.pdf",
                "crop_pixels_from_png": "rebuilt from results/genomewide_atac_validation/genomewide_atac_validation_by_family.tsv",
            }
        )
        writer.writerow(
            {
                "set": "distal_matched",
                "panel": "1",
                "title": "18-gene proximal promoter motif grammar",
                "role": "A priori TF-family motif-hit counts across proximal promoters",
                "source_pdf": "results/promoter_enrichment/target_promoter_tfbs_occurrence_threshold090.pdf",
                "crop_pixels_from_png": "0,220,4160,2020",
            }
        )
        writer.writerow(
            {
                "set": "distal_matched",
                "panel": "2",
                "title": "Promoter-restricted regional evidence synthesis",
                "role": "Regional HOCOMOCO motif-site log2 footprint-score ratios and target-gene coverage restricted to promoter-overlapping peaks",
                "source_pdf": "results/regulatory_synthesis_network/regulatory_evidence_synthesis_promoter_only.pdf",
                "crop_pixels_from_png": "rebuilt from results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/regional_target_summaries/regional_candidate_hocomoco_family_summary.tsv",
            }
        )
        writer.writerow(
            {
                "set": "distal_matched",
                "panel": "3",
                "title": "Non-promoter 20 kb regional evidence synthesis",
                "role": "Regional HOCOMOCO motif-site log2 footprint-score ratios and target-gene coverage restricted to non-promoter TSS +/-20 kb linked ATAC peaks",
                "source_pdf": "results/target_regulatory_neighborhood_20kb/target_tss20kb_sensitivity.pdf",
                "crop_pixels_from_png": "rebuilt from results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/regional_target_summaries/regional_candidate_hocomoco_family_summary.tsv",
            }
        )
        writer.writerow(
            {
                "set": "proximal_distal_combined",
                "panel": "1",
                "title": "18-gene proximal promoter motif grammar",
                "role": "A priori TF-family motif-hit counts across proximal promoters",
                "source_pdf": "results/promoter_enrichment/target_promoter_tfbs_occurrence_threshold090.pdf",
                "crop_pixels_from_png": "0,220,4160,2020",
            }
        )
        writer.writerow(
            {
                "set": "proximal_distal_combined",
                "panel": "2",
                "title": "Proximal plus distal regulatory evidence synthesis",
                "role": "Regional HOCOMOCO motif-site log2 footprint-score ratios and target-gene coverage for promoter versus non-promoter TSS +/-20 kb linked ATAC peaks",
                "source_pdf": "results/regulatory_synthesis_network/regulatory_evidence_synthesis_promoter_only.pdf",
                "crop_pixels_from_png": "rebuilt from results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/regional_target_summaries/regional_candidate_hocomoco_family_summary.tsv",
            }
        )
        writer.writerow(
            {
                "set": "proximal_distal_combined",
                "panel": "3",
                "title": "Genome-wide ATAC motif validation",
                "role": "HOCOMOCO matched-background motif validation across KO-vs-WT and NLS-vs-WT genome-wide differential ATAC peak sets",
                "source_pdf": "results/genomewide_atac_validation/genomewide_atac_validation_KO_vs_WT_NLS_vs_WT.pdf",
                "crop_pixels_from_png": "rebuilt from results/genomewide_atac_validation/genomewide_atac_validation_by_family.tsv",
            }
        )
        for panel in SENSITIVITY_PANELS:
            writer.writerow(
                {
                    "set": "20kb_sensitivity",
                    "panel": panel.label,
                    "title": panel.title,
                    "role": panel.role,
                    "source_pdf": str(panel.source_pdf),
                    "crop_pixels_from_png": ",".join(map(str, panel.crop or ())),
                }
            )

    readme = """# Main figure set

This folder contains PDF-only composite panels for the refined 18-gene regulatory story.

Primary panel:

- `main_figure_set_refined.pdf`

Alternative primary panels:

- `main_figure_set_distal_matched.pdf`
- `main_figure_set_proximal_distal_combined.pdf`

Companion sensitivity panel:

- `main_figure_set_20kb_sensitivity_addon.pdf`

The refined primary panel is a compact A4 portrait page with three numbered stages stacked vertically. It keeps the proximal promoter motif landscape without the redundant family-coverage bar, a promoter-restricted regional synthesis panel, and HOCOMOCO genome-wide ATAC motif validation for KO vs WT and NLS vs WT. RNA-versus-promoter accessibility and global DA peak burden are summarized in separate figures and omitted here to keep the main synthesis focused.

The distal-matched version keeps panels 1 and 2 unchanged, then replaces genome-wide motif validation with a matched non-promoter TSS +/-20 kb target-neighborhood synthesis panel. Unlike the earlier shared-axis draft, promoter and non-promoter panels now use separately stratified regional HOCOMOCO motif-site log2 footprint-score summaries.

The proximal-distal combined version keeps the genome-wide validation panel, but summarizes promoter and non-promoter TSS +/-20 kb regional footprint-score direction plus target coverage in a single evidence-synthesis panel. This is useful when the emphasis is direct comparison between promoter-restricted and expanded regulatory-neighborhood assignments.

The 20 kb add-on is intended as supplementary support. It shows that the TF-family pattern persists when target assignment is expanded from proximal promoters to TSS-centered +/-20 kb linked ATAC peaks.
"""
    (OUTDIR / "README.md").write_text(readme)


def main() -> None:
    write_manifest()
    build_main()
    build_distal_matched_version()
    build_proximal_distal_combined_version()
    build_sensitivity()
    print(f"Wrote refined PDF-only figure set to {OUTDIR}")


if __name__ == "__main__":
    main()
