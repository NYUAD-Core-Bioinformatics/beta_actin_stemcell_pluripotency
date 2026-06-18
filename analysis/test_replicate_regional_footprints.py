#!/usr/bin/env python3
"""Replicate-aware tests on regional TOBIAS footprint scores."""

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
import pandas as pd
import pyBigWig
from scipy import stats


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
REGION_ORDER = ["promoter", "tss20kb_nonpromoter", "tss20kb_distal_only", "tss20kb_all"]
REGION_LABELS = {
    "promoter": "Promoter",
    "tss20kb_nonpromoter": "20 kb non-promoter",
    "tss20kb_distal_only": "20 kb distal only",
    "tss20kb_all": "20 kb all linked",
}
CONTRASTS = [
    ("KO_vs_WT", "KO", "WT"),
    ("NLS_vs_WT", "NLS", "WT"),
    ("NLS_vs_KO", "NLS", "KO"),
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


def bh_adjust(pvalues: list[float]) -> list[float]:
    values = np.array([1.0 if math.isnan(x) else min(max(x, 0.0), 1.0) for x in pvalues], dtype=float)
    order = np.argsort(values)
    ranked = values[order]
    n = len(values)
    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adjusted, 0, 1)
    return out.tolist()


def read_manifest(path: Path) -> dict[str, str]:
    return {row["motif_id"]: row["family"] for row in read_tsv(path)}


def add_link(mapping: dict[str, dict[str, set[str]]], region: str, peak_id: str, gene: str) -> None:
    if peak_id and gene:
        mapping[region].setdefault(peak_id, set()).add(gene)


def read_region_peak_gene_links(promoter_links: Path, tss20kb_links: Path) -> dict[str, dict[str, set[str]]]:
    mapping: dict[str, dict[str, set[str]]] = defaultdict(dict)
    for row in read_tsv(promoter_links):
        add_link(mapping, "promoter", row.get("peak_id", ""), row.get("gene", ""))
    for row in read_tsv(tss20kb_links):
        peak_id = row.get("peak_id", "")
        gene = row.get("gene", "")
        link_class = row.get("link_class", "")
        add_link(mapping, "tss20kb_all", peak_id, gene)
        if link_class != "promoter":
            add_link(mapping, "tss20kb_nonpromoter", peak_id, gene)
        if link_class == "distal_tss20kb":
            add_link(mapping, "tss20kb_distal_only", peak_id, gene)
    return dict(mapping)


def overview_files(bindetect_dir: Path) -> list[Path]:
    return sorted(bindetect_dir.glob("_*/*_overview.txt"))


def motif_id_from_overview(path: Path) -> str:
    return path.parent.name.lstrip("_")


def make_region_family_sites(
    bindetect_dir: Path,
    motif_to_family: dict[str, str],
    region_peak_gene_links: dict[str, dict[str, set[str]]],
) -> dict[tuple[str, str], pd.DataFrame]:
    rows_by_key: dict[tuple[str, str], list[pd.DataFrame]] = defaultdict(list)
    usecols = ["TFBS_chr", "TFBS_start", "TFBS_end", "additional_1"]
    for overview_path in overview_files(bindetect_dir):
        motif_id = motif_id_from_overview(overview_path)
        family = motif_to_family.get(motif_id)
        if family not in FAMILY_ORDER:
            continue
        overview = pd.read_csv(overview_path, sep="\t", usecols=usecols, dtype={"TFBS_chr": str}, low_memory=False)
        overview["additional_1"] = overview["additional_1"].astype(str)
        overview["motif_id"] = motif_id
        overview["family"] = family
        for region, peak_to_genes in region_peak_gene_links.items():
            selected = overview[overview["additional_1"].isin(peak_to_genes)].copy()
            if selected.empty:
                continue
            selected["region"] = region
            rows_by_key[(region, family)].append(selected)

    out: dict[tuple[str, str], pd.DataFrame] = {}
    for key, chunks in rows_by_key.items():
        merged = pd.concat(chunks, ignore_index=True)
        merged = merged.drop_duplicates(["TFBS_chr", "TFBS_start", "TFBS_end", "motif_id", "additional_1"])
        out[key] = merged
    return out


def bigwig_values_for_sites(bw: pyBigWig.pyBigWig, sites: pd.DataFrame) -> np.ndarray:
    chroms = bw.chroms()
    values: list[float] = []
    for row in sites.itertuples(index=False):
        chrom = str(row.TFBS_chr)
        start = int(row.TFBS_start)
        end = int(row.TFBS_end)
        if chrom not in chroms or start >= end:
            continue
        chrom_len = chroms[chrom]
        if start < 0 or end > chrom_len:
            continue
        stat = bw.stats(chrom, start, end, type="mean", exact=True)[0]
        if stat is not None and not math.isnan(float(stat)):
            values.append(float(stat))
    return np.array(values, dtype=float)


def sample_scores(metadata: list[dict[str, str]], sites_by_key: dict[tuple[str, str], pd.DataFrame]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for sample in metadata:
        bw_path = Path(sample["footprint_bw"])
        if not bw_path.exists():
            raise SystemExit(f"Missing footprint bigWig: {bw_path}. Run analysis/run_replicate_tobias_scorebigwig.sh first.")
        with pyBigWig.open(str(bw_path)) as bw:
            for (region, family), sites in sorted(sites_by_key.items()):
                values = bigwig_values_for_sites(bw, sites)
                rows.append(
                    {
                        "sample_id": sample["sample_id"],
                        "condition": sample["condition"],
                        "replicate": sample["replicate"],
                        "region": region,
                        "region_label": REGION_LABELS.get(region, region),
                        "family": family,
                        "n_sites": len(sites),
                        "n_sites_scored": len(values),
                        "mean_footprint_score": float(np.mean(values)) if len(values) else math.nan,
                        "median_footprint_score": float(np.median(values)) if len(values) else math.nan,
                    }
                )
        print(f"Scored replicate footprint bigWig: {sample['sample_id']}", flush=True)
    return rows


def test_scores(score_rows: list[dict[str, object]], value_col: str = "mean_footprint_score") -> list[dict[str, object]]:
    df = pd.DataFrame(score_rows)
    rows: list[dict[str, object]] = []
    for region in REGION_ORDER:
        for family in FAMILY_ORDER:
            feature = df[(df["region"] == region) & (df["family"] == family)]
            if feature.empty:
                continue
            n_sites = int(feature["n_sites"].max())
            for contrast, condition_a, condition_b in CONTRASTS:
                a = feature[feature["condition"] == condition_a][value_col].astype(float).dropna().to_numpy()
                b = feature[feature["condition"] == condition_b][value_col].astype(float).dropna().to_numpy()
                if len(a) < 2 or len(b) < 2:
                    t_stat = math.nan
                    pvalue = math.nan
                else:
                    test = stats.ttest_ind(a, b, equal_var=False)
                    t_stat = float(test.statistic)
                    pvalue = float(test.pvalue)
                rows.append(
                    {
                        "region": region,
                        "region_label": REGION_LABELS.get(region, region),
                        "family": family,
                        "contrast": contrast,
                        "condition_a": condition_a,
                        "condition_b": condition_b,
                        "n_a": len(a),
                        "n_b": len(b),
                        "n_sites": n_sites,
                        "mean_a": float(np.mean(a)) if len(a) else math.nan,
                        "mean_b": float(np.mean(b)) if len(b) else math.nan,
                        "diff_a_minus_b": float(np.mean(a) - np.mean(b)) if len(a) and len(b) else math.nan,
                        "t_statistic": t_stat,
                        "pvalue": pvalue,
                    }
                )
    fdr = bh_adjust([float(row["pvalue"]) for row in rows])
    for row, adj in zip(rows, fdr, strict=True):
        row["fdr_bh_all_tests"] = adj
    return rows


def plot_tests(test_rows: list[dict[str, object]], out_prefix: Path) -> None:
    df = pd.DataFrame(test_rows)
    selected_regions = ["promoter", "tss20kb_nonpromoter"]
    selected_contrasts = ["KO_vs_WT", "NLS_vs_WT"]
    fig, axes = plt.subplots(
        len(selected_regions),
        len(selected_contrasts),
        figsize=(8.8, 7.0),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    values = df["diff_a_minus_b"].astype(float)
    vmax = max(0.01, float(np.nanmax(np.abs(values))))
    for i, region in enumerate(selected_regions):
        for j, contrast in enumerate(selected_contrasts):
            ax = axes[i, j]
            panel = (
                df[(df["region"] == region) & (df["contrast"] == contrast)]
                .set_index("family")
                .reindex(FAMILY_ORDER)
            )
            matrix = panel[["diff_a_minus_b"]].astype(float).to_numpy()
            im = ax.imshow(matrix, cmap="RdBu", vmin=-vmax, vmax=vmax, aspect="auto")
            ax.set_title(f"{REGION_LABELS[region]}: {contrast}", fontsize=10, fontweight="bold")
            ax.set_xticks([0])
            ax.set_xticklabels(["mean score\ndifference"], fontsize=8)
            ax.set_yticks(np.arange(len(FAMILY_ORDER)))
            ax.set_yticklabels(FAMILY_ORDER, fontsize=8)
            for y, family in enumerate(FAMILY_ORDER):
                value = panel.loc[family, "diff_a_minus_b"]
                fdr = panel.loc[family, "fdr_bh_all_tests"]
                label = "NA" if pd.isna(value) else f"{value:.3g}"
                if not pd.isna(fdr) and fdr < 0.10:
                    label += "*"
                ax.text(0, y, label, ha="center", va="center", fontsize=7)
    cb = fig.colorbar(im, ax=axes, fraction=0.035, pad=0.025)
    cb.set_label("condition A - condition B\nmean footprint score")
    fig.suptitle("Replicate-aware regional footprint-score tests", fontsize=13, fontweight="bold")
    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def write_readme(outdir: Path, n_features: int) -> None:
    text = f"""# Replicate-aware regional footprint-score tests

This analysis uses per-replicate TOBIAS `ScoreBigwig` tracks for the QC-clean sample set:
WT1, WT2, WT4, KO3, KO4, NLS1, and NLS2.

For each TF family and target-linked region, motif instances from the TOBIAS/BINDetect overview files were intersected with:

- target promoter-overlapping peaks;
- non-promoter TSS +/-20 kb linked peaks;
- distal-only TSS +/-20 kb linked peaks;
- all TSS +/-20 kb linked peaks.

For each replicate, the mean footprint score across motif instances was computed from that replicate's TOBIAS footprint-score bigWig. Welch two-sample tests were then run for KO vs WT, NLS vs WT, and NLS vs KO.

This is a replicate-aware regional footprint-score test over {n_features} family/region features. It is not a full replicate-aware BINDetect model. Because KO and NLS each have only two QC-clean replicates, p-values should be interpreted as supportive/diagnostic rather than definitive causal evidence.
"""
    (outdir / "README.md").write_text(text)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--metadata",
        default="results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/replicate_footprint_metadata.tsv",
    )
    parser.add_argument(
        "--bindetect-dir",
        default="results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/bindetect_candidate_hocomoco_compat",
    )
    parser.add_argument("--manifest", default="resources/H14CORE_candidate_mechanism_motifs.tsv")
    parser.add_argument("--promoter-links", default="results/atac_reanalysis/target_promoter_peak_DA.tsv")
    parser.add_argument("--tss20kb-links", default="results/target_regulatory_neighborhood_20kb/target_tss20kb_peak_links.tsv")
    parser.add_argument(
        "--outdir",
        default="results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/regional_family_tests",
    )
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    metadata = read_tsv(Path(args.metadata))
    motif_to_family = read_manifest(Path(args.manifest))
    region_peak_gene_links = read_region_peak_gene_links(Path(args.promoter_links), Path(args.tss20kb_links))
    sites_by_key = make_region_family_sites(Path(args.bindetect_dir), motif_to_family, region_peak_gene_links)
    score_rows = sample_scores(metadata, sites_by_key)
    test_rows = test_scores(score_rows)

    write_tsv(
        outdir / "replicate_regional_family_sample_scores.tsv",
        score_rows,
        [
            "sample_id",
            "condition",
            "replicate",
            "region",
            "region_label",
            "family",
            "n_sites",
            "n_sites_scored",
            "mean_footprint_score",
            "median_footprint_score",
        ],
    )
    write_tsv(
        outdir / "replicate_regional_family_tests.tsv",
        test_rows,
        [
            "region",
            "region_label",
            "family",
            "contrast",
            "condition_a",
            "condition_b",
            "n_a",
            "n_b",
            "n_sites",
            "mean_a",
            "mean_b",
            "diff_a_minus_b",
            "t_statistic",
            "pvalue",
            "fdr_bh_all_tests",
        ],
    )
    plot_tests(test_rows, outdir / "replicate_regional_family_tests")
    write_readme(outdir, len(sites_by_key))
    print(f"Wrote replicate-aware regional footprint tests to {outdir}")


if __name__ == "__main__":
    main()
