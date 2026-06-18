#!/usr/bin/env python3
import csv
import math
from pathlib import Path


OUTDIR = Path("results/atac_reanalysis")
PROMOTERS = Path("results/promoter_enrichment/target_promoters_1000up_100down_protein_coding.bed")
PEAKS = OUTDIR / "consensus_peaks.bed"
RESULT_MODELS = {
    "all_samples": OUTDIR / "edgeR",
    "no_WT3_KO2": OUTDIR / "edgeR_no_WT3_KO2",
}
CONTRASTS = ["KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO"]


def strip_chr(chrom):
    return chrom[3:] if chrom.startswith("chr") else chrom


def load_promoters(path):
    promoters = []
    with path.open() as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            gene, ensembl_id, panel = row[3].split("|", 2)
            promoters.append(
                {
                    "chrom": strip_chr(row[0]),
                    "start": int(row[1]),
                    "end": int(row[2]),
                    "gene": gene,
                    "ensembl_id": ensembl_id,
                    "panel": panel,
                    "strand": row[5] if len(row) > 5 else ".",
                }
            )
    return promoters


def load_peaks(path):
    peaks = []
    with path.open() as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            peaks.append(
                {
                    "chrom": row[0],
                    "start": int(row[1]),
                    "end": int(row[2]),
                    "peak_id": row[3],
                }
            )
    return peaks


def load_da_tables():
    da = {}
    for model, directory in RESULT_MODELS.items():
        for contrast in CONTRASTS:
            table = directory / f"{contrast}_edgeR.tsv"
            if not table.exists():
                continue
            with table.open() as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                for row in reader:
                    da.setdefault(row["peak_id"], {})[(model, contrast)] = {
                        "logFC": row.get("logFC", ""),
                        "logCPM": row.get("logCPM", ""),
                        "PValue": row.get("PValue", ""),
                        "FDR": row.get("FDR", ""),
                    }
    return da


def as_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def main():
    promoters = load_promoters(PROMOTERS)
    peaks = load_peaks(PEAKS)
    da = load_da_tables()

    peaks_by_chrom = {}
    for peak in peaks:
        peaks_by_chrom.setdefault(peak["chrom"], []).append(peak)

    detailed_rows = []
    summary = {}

    for promoter in promoters:
        overlapping = []
        for peak in peaks_by_chrom.get(promoter["chrom"], []):
            overlap = min(promoter["end"], peak["end"]) - max(promoter["start"], peak["start"])
            if overlap > 0:
                overlapping.append((peak, overlap))

        summary[promoter["gene"]] = {
            "gene": promoter["gene"],
            "ensembl_id": promoter["ensembl_id"],
            "panel": promoter["panel"],
            "chrom": promoter["chrom"],
            "promoter_start": promoter["start"],
            "promoter_end": promoter["end"],
            "strand": promoter["strand"],
            "n_consensus_peaks_overlapping_promoter": len(overlapping),
        }

        if not overlapping:
            detailed_rows.append(
                {
                    **summary[promoter["gene"]],
                    "peak_id": "",
                    "peak_start": "",
                    "peak_end": "",
                    "overlap_bp": "",
                }
            )
            continue

        for peak, overlap in overlapping:
            row = {
                **summary[promoter["gene"]],
                "peak_id": peak["peak_id"],
                "peak_start": peak["start"],
                "peak_end": peak["end"],
                "overlap_bp": overlap,
            }
            for model in RESULT_MODELS:
                for contrast in CONTRASTS:
                    metrics = da.get(peak["peak_id"], {}).get((model, contrast), {})
                    prefix = f"{model}_{contrast}"
                    row[f"{prefix}_logFC"] = metrics.get("logFC", "")
                    row[f"{prefix}_FDR"] = metrics.get("FDR", "")
            detailed_rows.append(row)

    for gene, row in summary.items():
        gene_rows = [r for r in detailed_rows if r["gene"] == gene and r["peak_id"]]
        for model in RESULT_MODELS:
            for contrast in CONTRASTS:
                fdr_key = f"{model}_{contrast}_FDR"
                lfc_key = f"{model}_{contrast}_logFC"
                fdrs = [as_float(r.get(fdr_key, "")) for r in gene_rows]
                lfcs = [as_float(r.get(lfc_key, "")) for r in gene_rows]
                finite_fdrs = [x for x in fdrs if math.isfinite(x)]
                row[f"{model}_{contrast}_min_FDR"] = min(finite_fdrs) if finite_fdrs else ""
                if finite_fdrs:
                    best_idx = min(range(len(fdrs)), key=lambda i: fdrs[i] if math.isfinite(fdrs[i]) else math.inf)
                    row[f"{model}_{contrast}_best_logFC"] = lfcs[best_idx]
                else:
                    row[f"{model}_{contrast}_best_logFC"] = ""

    detailed_file = OUTDIR / "target_promoter_peak_DA.tsv"
    summary_file = OUTDIR / "target_promoter_gene_DA_summary.tsv"

    detailed_fields = []
    for row in detailed_rows:
        for key in row:
            if key not in detailed_fields:
                detailed_fields.append(key)
    with detailed_file.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=detailed_fields)
        writer.writeheader()
        writer.writerows(detailed_rows)

    summary_fields = list(next(iter(summary.values())).keys())
    with summary_file.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=summary_fields)
        writer.writeheader()
        writer.writerows(summary.values())

    print(f"Wrote {detailed_file}")
    print(f"Wrote {summary_file}")


if __name__ == "__main__":
    main()
