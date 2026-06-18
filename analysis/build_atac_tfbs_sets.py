#!/usr/bin/env python3
"""Build BED files for ATAC motif enrichment from edgeR DA tables."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_da_table(path: Path):
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            row["start"] = int(float(row["start"]))
            row["end"] = int(float(row["end"]))
            row["logFC"] = float(row["logFC"])
            row["FDR"] = float(row["FDR"])
            yield row


def write_bed(rows, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for row in rows:
            writer.writerow([row["chrom"], row["start"], row["end"], row["peak_id"], "0", "+"])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--edgeR-dir", default="results/atac_reanalysis/edgeR_no_WT3_KO2")
    parser.add_argument("--outdir", default="results/atac_tfbs/edgeR_no_WT3_KO2")
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--min-abs-logfc", type=float, default=0.0)
    args = parser.parse_args()

    edgeR_dir = Path(args.edgeR_dir)
    outdir = Path(args.outdir)
    sets_dir = outdir / "sets"
    sets_dir.mkdir(parents=True, exist_ok=True)

    contrasts = ["KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO"]
    membership_rows = []
    summary_rows = []
    background_rows = None

    for contrast in contrasts:
        table = edgeR_dir / f"{contrast}_edgeR.tsv"
        if not table.exists():
            continue
        rows = list(read_da_table(table))
        if background_rows is None:
            background_rows = rows

        for direction, predicate in {
            "gain": lambda r: r["FDR"] < args.fdr and r["logFC"] > args.min_abs_logfc,
            "loss": lambda r: r["FDR"] < args.fdr and r["logFC"] < -args.min_abs_logfc,
        }.items():
            selected = [r for r in rows if predicate(r)]
            set_name = f"{contrast}_{direction}"
            write_bed(selected, sets_dir / f"{set_name}.bed")
            summary_rows.append(
                {
                    "set_name": set_name,
                    "contrast": contrast,
                    "direction": direction,
                    "n_peaks": len(selected),
                    "fdr_cutoff": args.fdr,
                    "min_abs_logfc": args.min_abs_logfc,
                }
            )
            for row in selected:
                membership_rows.append({"set_name": set_name, "peak_id": row["peak_id"]})

    if background_rows is None:
        raise SystemExit(f"No edgeR contrast files found in {edgeR_dir}")

    write_bed(background_rows, outdir / "tested_background_peaks.bed")

    with (outdir / "set_membership.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["set_name", "peak_id"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(membership_rows)

    with (outdir / "set_summary.tsv").open("w", newline="") as handle:
        fields = ["set_name", "contrast", "direction", "n_peaks", "fdr_cutoff", "min_abs_logfc"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"Wrote ATAC TFBS sets to {outdir}")


if __name__ == "__main__":
    main()
