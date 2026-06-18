#!/usr/bin/env python3
"""Annotate and collapse HOCOMOCO motif enrichment by motif cluster."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_cluster_map(path: Path) -> dict[str, dict[str, str]]:
    mapping: dict[str, dict[str, str]] = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            representative = row["Representative_Motif"]
            members = [x.strip() for x in row["Clustered_Motifs"].split(";") if x.strip()]
            cluster_id = representative
            for motif in set([representative] + members):
                mapping[motif] = {
                    "hocomoco_cluster_id": cluster_id,
                    "hocomoco_representative_motif": representative,
                    "hocomoco_cluster_size": row["Cluster_Size"],
                    "hocomoco_primary_family": row["Primary_Family"],
                    "hocomoco_primary_subfamily": row["Primary_Subfamily"],
                    "hocomoco_representative_gene": row["Representative_Motif_Gene_Symbol"],
                    "hocomoco_cluster_gene_symbols": row["Clustered_Motifs_Gene_Symbols"],
                }
    return mapping


def read_table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        fields = reader.fieldnames or []
    return fields, rows


def write_table(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def annotate_rows(rows: list[dict[str, str]], cluster_map: dict[str, dict[str, str]]) -> list[dict[str, str]]:
    annotated = []
    missing_count = 0
    for row in rows:
        out = dict(row)
        cluster = cluster_map.get(row["motif_id"])
        if cluster is None:
            missing_count += 1
            cluster = {
                "hocomoco_cluster_id": row["motif_id"],
                "hocomoco_representative_motif": row["motif_id"],
                "hocomoco_cluster_size": "1",
                "hocomoco_primary_family": "",
                "hocomoco_primary_subfamily": "",
                "hocomoco_representative_gene": row.get("motif_name", row["motif_id"]).split(".", 1)[0],
                "hocomoco_cluster_gene_symbols": row.get("motif_name", row["motif_id"]).split(".", 1)[0],
            }
        out.update(cluster)
        out["hocomoco_cluster_missing"] = str(cluster_map.get(row["motif_id"]) is None)
        annotated.append(out)
    if missing_count:
        print(f"Warning: {missing_count} motifs were not present in the HOCOMOCO cluster map")
    return annotated


def collapse_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    best: dict[tuple[str, str], dict[str, str]] = {}
    for row in rows:
        key = (row["set_name"], row["hocomoco_cluster_id"])
        current = best.get(key)
        if current is None:
            best[key] = row
            continue
        candidate_rank = (
            float(row.get("fdr_bh_within_set", "1") or "1"),
            float(row.get("pvalue_enrichment", "1") or "1"),
            -float(row.get("log2_odds_ratio_haldane", "0") or "0"),
        )
        current_rank = (
            float(current.get("fdr_bh_within_set", "1") or "1"),
            float(current.get("pvalue_enrichment", "1") or "1"),
            -float(current.get("log2_odds_ratio_haldane", "0") or "0"),
        )
        if candidate_rank < current_rank:
            best[key] = row
    return sorted(best.values(), key=lambda r: (r["set_name"], float(r.get("fdr_bh_within_set", "1") or "1"), r["hocomoco_cluster_id"]))


def collapse_best_by_family(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    best: dict[tuple[str, str], dict[str, str]] = {}
    for row in rows:
        if row.get("family", "Other") == "Other":
            continue
        key = (row["set_name"], row["family"])
        current = best.get(key)
        if current is None:
            best[key] = row
            continue
        candidate_rank = (
            float(row.get("fdr_bh_within_set", "1") or "1"),
            float(row.get("pvalue_enrichment", "1") or "1"),
            -float(row.get("log2_odds_ratio_haldane", "0") or "0"),
        )
        current_rank = (
            float(current.get("fdr_bh_within_set", "1") or "1"),
            float(current.get("pvalue_enrichment", "1") or "1"),
            -float(current.get("log2_odds_ratio_haldane", "0") or "0"),
        )
        if candidate_rank < current_rank:
            best[key] = row
    return sorted(best.values(), key=lambda r: (r["set_name"], r["family"]))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--enrichment", required=True)
    parser.add_argument("--clusters", default="resources/H14CORE-CLUSTERED_cluster_list.tsv")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    fields, rows = read_table(Path(args.enrichment))
    cluster_map = read_cluster_map(Path(args.clusters))
    annotated = annotate_rows(rows, cluster_map)
    extra_fields = [
        "hocomoco_cluster_id",
        "hocomoco_representative_motif",
        "hocomoco_cluster_size",
        "hocomoco_primary_family",
        "hocomoco_primary_subfamily",
        "hocomoco_representative_gene",
        "hocomoco_cluster_gene_symbols",
        "hocomoco_cluster_missing",
    ]
    annotated_fields = fields + [f for f in extra_fields if f not in fields]
    collapsed = collapse_rows(annotated)
    collapsed_best = collapse_best_by_family(collapsed)

    outdir = Path(args.outdir)
    write_table(outdir / "matched_motif_enrichment_hocomoco_cluster_annotated.tsv", annotated_fields, annotated)
    write_table(outdir / "matched_motif_enrichment_collapsed_by_hocomoco_cluster.tsv", annotated_fields, collapsed)
    write_table(outdir / "matched_motif_enrichment_collapsed_best_by_family.tsv", annotated_fields, collapsed_best)
    print(f"Wrote HOCOMOCO cluster-collapsed motif tables to {outdir}")


if __name__ == "__main__":
    main()
