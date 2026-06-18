#!/usr/bin/env python3
"""Assess whether the reconstructed ATAC data support footprinting analyses.

The goal is deliberately practical: decide whether TOBIAS/diffTF-style
footprinting is reasonable globally, and whether the 18-gene target layer has
enough motif instances for statistical footprinting rather than exploratory
visualization.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path


DEFAULT_LIBRARY_SIZES = Path("results/atac_reanalysis/edgeR_no_WT3_KO2/library_sizes.tsv")
DEFAULT_SET_SUMMARY = Path("results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/matched_set_summary.tsv")
DEFAULT_MOTIF_ENRICHMENT = Path("results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/matched_motif_enrichment.tsv")
DEFAULT_OUTDIR = Path("results/footprinting/edgeR_no_WT3_KO2")

MIN_REPLICATES = 2
MIN_CONDITION_PEAK_FRAGMENTS = 15_000_000
MIN_MEDIAN_REPLICATE_PEAK_FRAGMENTS = 8_000_000
MIN_GLOBAL_SET_PEAKS = 1_000
MIN_TARGET_SET_PEAKS = 500
SUPPORTED_MOTIF_SITES = 1_000
BORDERLINE_MOTIF_SITES = 500
EXPLORATORY_MOTIF_SITES = 100


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def parse_float(value: str | None, default: float = math.nan) -> float:
    if value is None or value == "" or value.upper() == "NA":
        return default
    try:
        return float(value)
    except ValueError:
        return default


def summarize_depth(rows: list[dict[str, str]]) -> tuple[list[dict[str, object]], bool]:
    by_condition: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_condition[row["condition"]].append(row)

    summaries = []
    all_pass = True
    for condition in sorted(by_condition):
        reps = by_condition[condition]
        sizes = [int(float(row["lib.size"])) for row in reps]
        total = sum(sizes)
        median_size = int(statistics.median(sizes))
        min_size = min(sizes)
        pass_depth = (
            len(reps) >= MIN_REPLICATES
            and total >= MIN_CONDITION_PEAK_FRAGMENTS
            and median_size >= MIN_MEDIAN_REPLICATE_PEAK_FRAGMENTS
        )
        all_pass = all_pass and pass_depth
        reasons = []
        if len(reps) < MIN_REPLICATES:
            reasons.append(f"only {len(reps)} replicate(s)")
        if total < MIN_CONDITION_PEAK_FRAGMENTS:
            reasons.append(f"condition total {total:,} < {MIN_CONDITION_PEAK_FRAGMENTS:,}")
        if median_size < MIN_MEDIAN_REPLICATE_PEAK_FRAGMENTS:
            reasons.append(f"median replicate {median_size:,} < {MIN_MEDIAN_REPLICATE_PEAK_FRAGMENTS:,}")
        if not reasons:
            reasons.append("passes replicate and consensus-peak fragment thresholds")
        summaries.append(
            {
                "condition": condition,
                "n_replicates": len(reps),
                "samples": ",".join(row["sample_id"] for row in reps),
                "total_consensus_peak_fragments": total,
                "median_consensus_peak_fragments": median_size,
                "min_consensus_peak_fragments": min_size,
                "footprinting_depth_call": "pass" if pass_depth else "borderline_or_fail",
                "rationale": "; ".join(reasons),
            }
        )
    return summaries, all_pass


def classify_set(row: dict[str, str], depth_pass: bool) -> dict[str, object]:
    set_name = row["set_name"]
    target_peaks = int(float(row["target_peaks"]))
    is_global = set_name.startswith("global_")
    if is_global and depth_pass and target_peaks >= MIN_GLOBAL_SET_PEAKS:
        call = "supports_global_aggregate_footprinting"
        rationale = "large DA peak set and sufficient QC-clean consensus-peak fragment depth"
    elif is_global and target_peaks >= MIN_GLOBAL_SET_PEAKS:
        call = "depth_limited_global_footprinting"
        rationale = "large DA peak set, but one or more conditions miss depth thresholds"
    elif not is_global and target_peaks >= MIN_TARGET_SET_PEAKS and depth_pass:
        call = "possible_target_layer_footprinting"
        rationale = "target layer has enough peaks for aggregate testing"
    else:
        call = "too_sparse_for_statistical_target_footprinting"
        rationale = (
            f"{target_peaks} target peaks; target-specific footprinting threshold is "
            f"{MIN_TARGET_SET_PEAKS} peaks or more"
        )
    return {
        "set_name": set_name,
        "contrast": row["contrast"],
        "direction": row["direction"],
        "analysis_layer": "global" if is_global else "18_gene_target_linked",
        "target_peaks": target_peaks,
        "matched_background_peaks": int(float(row["matched_background_peaks"])),
        "footprinting_set_call": call,
        "rationale": rationale,
    }


def classify_motif(row: dict[str, str], set_calls: dict[str, str], depth_pass: bool) -> dict[str, object]:
    set_name = row["set_name"]
    target_hits = int(float(row["target_hits"]))
    target_total = int(float(row["target_total"]))
    is_global = set_name.startswith("global_")
    fdr = parse_float(row["fdr_bh_within_set"], 1.0)
    log2_or = parse_float(row["log2_odds_ratio_haldane"], 0.0)

    if fdr > 0.10 or log2_or <= 0:
        call = "not_prioritized"
        rationale = "not enriched at FDR <= 0.10 with positive log2 odds ratio"
    elif is_global and depth_pass and target_hits >= SUPPORTED_MOTIF_SITES:
        call = "supported_global_candidate"
        rationale = f"{target_hits} motif-positive DA peaks; enough sites for aggregate footprinting"
    elif is_global and depth_pass and target_hits >= BORDERLINE_MOTIF_SITES:
        call = "borderline_global_candidate"
        rationale = f"{target_hits} motif-positive DA peaks; possible but less stable"
    elif is_global and depth_pass and target_hits >= EXPLORATORY_MOTIF_SITES:
        call = "exploratory_global_candidate"
        rationale = f"{target_hits} motif-positive DA peaks; use aggregate plots, not strong inference"
    elif not is_global:
        call = "not_supported_for_target_specific_footprinting"
        rationale = (
            f"{target_hits} motif-positive peaks in {target_total} target-linked peaks; "
            "too sparse for target-specific footprint statistics"
        )
    else:
        call = "not_supported_low_site_count"
        rationale = f"{target_hits} motif-positive DA peaks"

    return {
        "set_name": set_name,
        "contrast": row["contrast"],
        "direction": row["direction"],
        "motif_id": row["motif_id"],
        "family": row["family"],
        "target_hits": target_hits,
        "target_total": target_total,
        "target_hit_fraction": row["target_hit_fraction"],
        "log2_odds_ratio_haldane": row["log2_odds_ratio_haldane"],
        "fdr_bh_within_set": row["fdr_bh_within_set"],
        "footprinting_set_call": set_calls.get(set_name, ""),
        "footprinting_motif_call": call,
        "rationale": rationale,
    }


def write_tobias_plan(outdir: Path) -> Path:
    path = outdir / "run_tobias_footprinting.sh"
    script = """#!/usr/bin/env bash
set -euo pipefail

# Run from the project root. This uses only QC-clean replicate BAMs:
# WT1/WT2/WT4, KO3/KO4, and NLS1/NLS2.

CORES="${CORES:-4}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib}"

GENOME="resources/Mus_musculus.GRCm38.dna.toplevel.fa"
GENOME_GZ="resources/Mus_musculus.GRCm38.dna.toplevel.fa.gz"
PEAKS="results/atac_reanalysis/consensus_peaks.bed"
MOTIFS="resources/H14CORE_meme_format.meme"
BAMDIR="results/atac_reanalysis/replicate_bams"
OUTDIR="results/footprinting/edgeR_no_WT3_KO2/tobias"
POOLED="${OUTDIR}/pooled_bams"
ATACORRECT="${OUTDIR}/atacorrect"
SCORES="${OUTDIR}/scorebigwig"

mkdir -p "${POOLED}" "${ATACORRECT}/WT" "${ATACORRECT}/KO" "${ATACORRECT}/NLS" "${SCORES}"

if [[ ! -s "${GENOME}" ]]; then
  gzip -dc "${GENOME_GZ}" > "${GENOME}"
fi

if [[ ! -s "${GENOME}.fai" ]]; then
  samtools faidx "${GENOME}"
fi

if [[ ! -s "${POOLED}/WT.clean.bam" ]]; then
  samtools merge -@ "${CORES}" -f "${POOLED}/WT.clean.bam" "${BAMDIR}/WT1.bam" "${BAMDIR}/WT2.bam" "${BAMDIR}/WT4.bam"
fi
if [[ ! -s "${POOLED}/KO.clean.bam" ]]; then
  samtools merge -@ "${CORES}" -f "${POOLED}/KO.clean.bam" "${BAMDIR}/KO3.bam" "${BAMDIR}/KO4.bam"
fi
if [[ ! -s "${POOLED}/NLS.clean.bam" ]]; then
  samtools merge -@ "${CORES}" -f "${POOLED}/NLS.clean.bam" "${BAMDIR}/NLS1.bam" "${BAMDIR}/NLS2.bam"
fi

for condition in WT KO NLS; do
  if [[ ! -s "${POOLED}/${condition}.clean.bam.bai" ]]; then
    samtools index -@ "${CORES}" "${POOLED}/${condition}.clean.bam"
  fi

  conda run -n rbio TOBIAS ATACorrect \\
    --bam "${POOLED}/${condition}.clean.bam" \\
    --genome "${GENOME}" \\
    --peaks "${PEAKS}" \\
    --outdir "${ATACORRECT}/${condition}" \\
    --prefix "${condition}" \\
    --cores "${CORES}"

  conda run -n rbio TOBIAS ScoreBigwig \\
    --signal "${ATACORRECT}/${condition}/${condition}_corrected.bw" \\
    --regions "${PEAKS}" \\
    --output "${SCORES}/${condition}_footprints.bw" \\
    --cores "${CORES}"
done

conda run -n rbio TOBIAS BINDetect \\
  --signals "${SCORES}/WT_footprints.bw" "${SCORES}/KO_footprints.bw" "${SCORES}/NLS_footprints.bw" \\
  --cond-names WT KO NLS \\
  --motifs "${MOTIFS}" \\
  --genome "${GENOME}" \\
  --peaks "${PEAKS}" \\
  --outdir "${OUTDIR}/bindetect_hocomoco" \\
  --prefix hocomoco_core \\
  --skip-excel \\
  --cores "${CORES}"
"""
    path.write_text(script)
    path.chmod(0o755)
    return path


def write_readme(
    outdir: Path,
    depth_rows: list[dict[str, object]],
    set_rows: list[dict[str, object]],
    motif_rows: list[dict[str, object]],
    depth_pass: bool,
    tobias_plan: Path,
) -> None:
    global_sets = [row for row in set_rows if row["analysis_layer"] == "global"]
    target_sets = [row for row in set_rows if row["analysis_layer"] != "global"]
    prioritized_calls = {
        "supported_global_candidate",
        "borderline_global_candidate",
        "exploratory_global_candidate",
    }
    prioritized_by_set: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in motif_rows:
        if row["footprinting_motif_call"] in prioritized_calls and str(row["set_name"]).startswith("global_"):
            prioritized_by_set[str(row["set_name"])].append(row)
    for set_name in prioritized_by_set:
        prioritized_by_set[set_name] = sorted(
            prioritized_by_set[set_name],
            key=lambda row: (
                float(row["fdr_bh_within_set"]),
                -float(row["target_hits"]),
            ),
        )[:8]

    lines = [
        "# Footprinting readiness audit",
        "",
        "This audit asks whether the QC-clean reconstructed ATAC data support chromVAR/diffTF/TOBIAS-style analyses.",
        "The counts used here are consensus-peak fragment counts from the edgeR no-WT3/no-KO2 analysis, not total aligned reads.",
        "",
        "## Go/no-go",
        "",
        f"- Global aggregate footprinting: {'supported' if depth_pass else 'borderline'} for broad DA peak sets.",
        "- 18-gene target-linked footprinting: not supported as a statistical test; the target sets contain too few DA peaks.",
        "- Recommended next step: run TOBIAS/BINDetect globally with HOCOMOCO motifs, then inspect AP-1/SRF gain and KLF/STAT/TEAD/PAX loss candidates.",
        "- chromVAR remains useful for replicate-level motif activity, but it is a motif deviation method rather than a footprinting method.",
        "",
        "## Condition depth",
        "",
        "| Condition | Replicates | Samples | Consensus-peak fragments | Median per replicate | Call |",
        "|---|---:|---|---:|---:|---|",
    ]
    for row in depth_rows:
        lines.append(
            f"| {row['condition']} | {row['n_replicates']} | {row['samples']} | "
            f"{int(row['total_consensus_peak_fragments']):,} | "
            f"{int(row['median_consensus_peak_fragments']):,} | {row['footprinting_depth_call']} |"
        )

    lines.extend(
        [
            "",
            "## Set support",
            "",
            "| Layer | Set | Target peaks | Call |",
            "|---|---|---:|---|",
        ]
    )
    for row in global_sets + target_sets:
        lines.append(
            f"| {row['analysis_layer']} | {row['set_name']} | {row['target_peaks']} | "
            f"{row['footprinting_set_call']} |"
        )

    lines.extend(
        [
            "",
            "## Prioritized global footprinting candidates",
            "",
            "| Set | Motif | Family | Motif-positive DA peaks | log2 OR | FDR | Readiness |",
            "|---|---|---|---:|---:|---:|---|",
        ]
    )
    for set_name in [row["set_name"] for row in global_sets]:
        for row in prioritized_by_set.get(str(set_name), []):
            lines.append(
                f"| {row['set_name']} | {row['motif_id']} | {row['family']} | "
                f"{row['target_hits']} / {row['target_total']} | "
                f"{float(row['log2_odds_ratio_haldane']):.3g} | "
                f"{float(row['fdr_bh_within_set']):.3g} | "
                f"{row['footprinting_motif_call']} |"
            )

    lines.extend(
        [
            "",
            "## Outputs",
            "",
            "- `condition_depth_summary.tsv`: replicate/depth support by condition.",
            "- `set_footprinting_readiness.tsv`: global and target-set support calls.",
            "- `motif_footprinting_candidates.tsv`: motif-level readiness calls.",
            f"- `{tobias_plan.name}`: executable TOBIAS command plan using QC-clean pooled condition BAMs.",
            "",
            "The TOBIAS script has not been launched by this audit. It will create pooled BAMs, corrected cutsite bigWigs, footprint-score bigWigs, and BINDetect output under `results/footprinting/edgeR_no_WT3_KO2/tobias`.",
        ]
    )
    (outdir / "README.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--library-sizes", default=DEFAULT_LIBRARY_SIZES)
    parser.add_argument("--set-summary", default=DEFAULT_SET_SUMMARY)
    parser.add_argument("--motif-enrichment", default=DEFAULT_MOTIF_ENRICHMENT)
    parser.add_argument("--outdir", default=DEFAULT_OUTDIR)
    args = parser.parse_args()

    library_sizes = read_tsv(Path(args.library_sizes))
    set_summary = read_tsv(Path(args.set_summary))
    motifs = read_tsv(Path(args.motif_enrichment))
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    depth_rows, depth_pass = summarize_depth(library_sizes)
    set_rows = [classify_set(row, depth_pass) for row in set_summary]
    set_calls = {row["set_name"]: row["footprinting_set_call"] for row in set_rows}
    motif_rows = [classify_motif(row, set_calls, depth_pass) for row in motifs]

    write_tsv(
        outdir / "condition_depth_summary.tsv",
        depth_rows,
        [
            "condition",
            "n_replicates",
            "samples",
            "total_consensus_peak_fragments",
            "median_consensus_peak_fragments",
            "min_consensus_peak_fragments",
            "footprinting_depth_call",
            "rationale",
        ],
    )
    write_tsv(
        outdir / "set_footprinting_readiness.tsv",
        set_rows,
        [
            "set_name",
            "contrast",
            "direction",
            "analysis_layer",
            "target_peaks",
            "matched_background_peaks",
            "footprinting_set_call",
            "rationale",
        ],
    )
    write_tsv(
        outdir / "motif_footprinting_candidates.tsv",
        motif_rows,
        [
            "set_name",
            "contrast",
            "direction",
            "motif_id",
            "family",
            "target_hits",
            "target_total",
            "target_hit_fraction",
            "log2_odds_ratio_haldane",
            "fdr_bh_within_set",
            "footprinting_set_call",
            "footprinting_motif_call",
            "rationale",
        ],
    )
    tobias_plan = write_tobias_plan(outdir)
    write_readme(outdir, depth_rows, set_rows, motif_rows, depth_pass, tobias_plan)
    print(f"Wrote footprinting readiness audit to {outdir}")


if __name__ == "__main__":
    main()
