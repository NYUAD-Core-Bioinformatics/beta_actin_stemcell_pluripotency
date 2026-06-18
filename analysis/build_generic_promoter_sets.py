#!/usr/bin/env python3
"""Build generic promoter BED sets for the target genes and a background universe.

The default promoter window is TSS -1000 bp to TSS +100 bp, strand-aware.
Input annotation is expected to be a GENCODE/Ensembl-style GTF with gene records.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path


TARGET_GROUPS = {
    "ECM_niche": ["Col1a1", "Col1a2", "Hapln1", "Tnc", "Slit1", "Col4a6", "Col4a5"],
    "pluripotency_lineage_TF": ["Stat3", "Klf5", "Hand1", "Pax6", "T", "Cdx2"],
    "mechanosensing_adhesion": ["Itgav", "Vcl", "Piezo1", "Lmna", "Itga1"],
}


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "rt")


def parse_attrs(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for part in raw.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        if " " not in part:
            continue
        key, value = part.split(" ", 1)
        attrs[key] = value.strip().strip('"')
    return attrs


def read_gene_records(gtf: Path) -> list[dict[str, str]]:
    records = []
    with open_text(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = parse_attrs(fields[8])
            gene_id = attrs.get("gene_id", "")
            gene_name = attrs.get("gene_name", "")
            gene_type = attrs.get("gene_type") or attrs.get("gene_biotype") or ""
            if not gene_id or not gene_name:
                continue
            records.append(
                {
                    "chrom": fields[0],
                    "start_1based": int(fields[3]),
                    "end_1based": int(fields[4]),
                    "strand": fields[6],
                    "gene_id": gene_id.split(".")[0],
                    "gene_id_version": gene_id,
                    "gene_name": gene_name,
                    "gene_type": gene_type,
                }
            )
    return records


def promoter_interval(record: dict[str, str], upstream: int, downstream: int) -> tuple[int, int]:
    start_1 = int(record["start_1based"])
    end_1 = int(record["end_1based"])
    strand = record["strand"]
    if strand == "+":
        tss0 = start_1 - 1
        start = max(0, tss0 - upstream)
        end = tss0 + downstream + 1
    elif strand == "-":
        tss0 = end_1 - 1
        start = max(0, tss0 - downstream)
        end = tss0 + upstream + 1
    else:
        raise ValueError(f"Unsupported strand: {strand}")
    return start, end


def bed_row(record: dict[str, str], upstream: int, downstream: int, group: str) -> list[str]:
    start, end = promoter_interval(record, upstream, downstream)
    name = "|".join([record["gene_name"], record["gene_id"], group])
    return [
        record["chrom"],
        str(start),
        str(end),
        name,
        "0",
        record["strand"],
    ]


def write_bed(path: Path, rows: list[list[str]]) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)


def write_table(path: Path, rows: list[dict[str, str]]) -> None:
    fields = [
        "gene_name",
        "gene_id",
        "gene_id_version",
        "gene_group",
        "gene_type",
        "chrom",
        "start_1based",
        "end_1based",
        "strand",
    ]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", default="resources/gencode.vM25.annotation.gtf.gz")
    parser.add_argument("--outdir", default="results/promoter_enrichment")
    parser.add_argument("--upstream", type=int, default=1000)
    parser.add_argument("--downstream", type=int, default=100)
    parser.add_argument(
        "--background",
        choices=["protein_coding", "all_gene_types"],
        default="protein_coding",
        help="Universe for generic promoter enrichment.",
    )
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    records = read_gene_records(Path(args.gtf))
    by_name: dict[str, list[dict[str, str]]] = {}
    for rec in records:
        by_name.setdefault(rec["gene_name"], []).append(rec)

    target_to_group = {
        gene: group
        for group, genes in TARGET_GROUPS.items()
        for gene in genes
    }
    target_names = list(target_to_group)

    selected_targets: list[dict[str, str]] = []
    missing_targets: list[str] = []
    for gene in target_names:
        candidates = by_name.get(gene, [])
        if not candidates:
            missing_targets.append(gene)
            continue
        protein_coding = [x for x in candidates if x["gene_type"] == "protein_coding"]
        chosen = protein_coding[0] if protein_coding else candidates[0]
        chosen = dict(chosen)
        chosen["gene_group"] = target_to_group[gene]
        selected_targets.append(chosen)

    if args.background == "protein_coding":
        background_records = [r for r in records if r["gene_type"] == "protein_coding"]
    else:
        background_records = records

    # Keep one promoter per gene symbol to avoid overweighting genes with duplicate records.
    seen = set()
    dedup_background = []
    for rec in background_records:
        if rec["gene_name"] in seen:
            continue
        seen.add(rec["gene_name"])
        rec = dict(rec)
        rec["gene_group"] = "background"
        dedup_background.append(rec)

    target_set = {r["gene_name"] for r in selected_targets}
    background_without_targets = [r for r in dedup_background if r["gene_name"] not in target_set]

    suffix = f"{args.upstream}up_{args.downstream}down_{args.background}"
    target_bed = [bed_row(r, args.upstream, args.downstream, r["gene_group"]) for r in selected_targets]
    background_bed = [bed_row(r, args.upstream, args.downstream, "background") for r in background_without_targets]
    universe_bed = target_bed + background_bed

    write_bed(outdir / f"target_promoters_{suffix}.bed", target_bed)
    write_bed(outdir / f"background_promoters_{suffix}.bed", background_bed)
    write_bed(outdir / f"universe_promoters_{suffix}.bed", universe_bed)
    write_table(outdir / f"target_promoters_{suffix}.tsv", selected_targets)
    write_table(outdir / f"background_promoters_{suffix}.tsv", background_without_targets)

    with open(outdir / f"promoter_set_summary_{suffix}.txt", "w") as fh:
        fh.write(f"gtf\t{args.gtf}\n")
        fh.write(f"upstream\t{args.upstream}\n")
        fh.write(f"downstream\t{args.downstream}\n")
        fh.write(f"background\t{args.background}\n")
        fh.write(f"target_promoters\t{len(target_bed)}\n")
        fh.write(f"background_promoters\t{len(background_bed)}\n")
        fh.write(f"missing_targets\t{','.join(missing_targets) if missing_targets else '-'}\n")

    print(f"Wrote {len(target_bed)} target promoters and {len(background_bed)} background promoters to {outdir}")
    if missing_targets:
        print("Missing targets:", ", ".join(missing_targets))


if __name__ == "__main__":
    main()
