#!/usr/bin/env python3
"""Deeper motif enrichment for reconstructed ATAC peak sets.

This workflow extends the first-pass ATAC motif analysis in two ways:

1. It recomputes motif enrichment using matched backgrounds binned by sequence
   and peak properties.
2. It builds a targeted 18-gene regulatory peak layer from the local GTF and
   tests motifs in target-linked DA peaks against matched same-direction DA
   backgrounds.

The supplied quadrant tables do not expose genomic coordinates, so the targeted
layer uses reconstructed consensus peaks linked to the 18 genes by promoter,
gene-body, or TSS-proximal overlap.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

from atac_motif_enrichment import (
    DEFAULT_REGEX,
    background_freq,
    bh_fdr,
    encode_sequences,
    family_from_name,
    fisher_enrichment_p,
    parse_fasta,
    parse_meme,
    prepare_pwm,
    scan_pwm_presence,
)


TARGET_CONTRASTS = ("KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO")
DA_TARGET_CONTRASTS = ("KO_vs_WT", "NLS_vs_WT")


def strip_version(gene_id: str) -> str:
    return gene_id.split(".", 1)[0]


def parse_gtf_attributes(raw: str) -> dict[str, str]:
    attrs = {}
    for match in re.finditer(r'(\S+) "([^"]*)";', raw):
        attrs[match.group(1)] = match.group(2)
    return attrs


def normalize_chrom(chrom: str) -> str:
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    if chrom == "M":
        return "MT"
    return chrom


def parse_gtf_genes(gtf_path: Path) -> list[dict[str, object]]:
    genes = []
    with gzip.open(gtf_path, "rt") as handle:
        for raw in handle:
            if not raw or raw.startswith("#"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = parse_gtf_attributes(fields[8])
            gene_name = attrs.get("gene_name")
            gene_id = attrs.get("gene_id")
            gene_type = attrs.get("gene_type") or attrs.get("gene_biotype")
            if not gene_name or not gene_id:
                continue
            start0 = int(fields[3]) - 1
            end = int(fields[4])
            strand = fields[6]
            tss = start0 if strand == "+" else end - 1
            genes.append(
                {
                    "chrom": normalize_chrom(fields[0]),
                    "start": start0,
                    "end": end,
                    "strand": strand,
                    "tss": tss,
                    "gene_id": strip_version(gene_id),
                    "gene_name": gene_name,
                    "gene_type": gene_type,
                }
            )
    return genes


def promoter_interval(gene: dict[str, object], upstream: int, downstream: int) -> tuple[int, int]:
    tss = int(gene["tss"])
    strand = str(gene["strand"])
    if strand == "+":
        start = max(0, tss - upstream)
        end = tss + downstream + 1
    else:
        start = max(0, tss - downstream)
        end = tss + upstream + 1
    return start, end


def interval_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def read_target_table(path: Path) -> tuple[list[str], dict[str, str], dict[str, str]]:
    genes = []
    groups = {}
    ids = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            gene = row["gene_name"]
            if gene not in groups:
                genes.append(gene)
            groups[gene] = row.get("gene_group", "")
            ids[gene] = strip_version(row.get("gene_id", ""))
    return genes, groups, ids


def read_quadrant_genes(paths: list[Path], target_genes: set[str]) -> dict[str, set[str]]:
    out: dict[str, set[str]] = defaultdict(set)
    for path in paths:
        if not path.exists():
            continue
        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                gene = row.get("Gene", "")
                contrast = row.get("Contrast", "")
                if gene in target_genes and contrast:
                    out[contrast].add(gene)
    return out


def read_edgeR_tables(edgeR_dir: Path) -> tuple[list[str], dict[str, dict[str, object]]]:
    peak_order: list[str] = []
    peaks: dict[str, dict[str, object]] = {}
    for contrast in TARGET_CONTRASTS:
        table = edgeR_dir / f"{contrast}_edgeR.tsv"
        if not table.exists():
            continue
        with table.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                peak_id = row["peak_id"]
                if peak_id not in peaks:
                    peaks[peak_id] = {
                        "peak_id": peak_id,
                        "chrom": normalize_chrom(row["chrom"]),
                        "start": int(float(row["start"])),
                        "end": int(float(row["end"])),
                    }
                    peak_order.append(peak_id)
                peaks[peak_id][f"{contrast}_logFC"] = float(row["logFC"])
                peaks[peak_id][f"{contrast}_FDR"] = float(row["FDR"])
                peaks[peak_id][f"{contrast}_logCPM"] = float(row["logCPM"])
    return peak_order, peaks


def read_rna_results(rna_dir: Path, genes: list[dict[str, object]]) -> dict[str, dict[str, object]]:
    id_to_name = {str(g["gene_id"]): str(g["gene_name"]) for g in genes}
    out: dict[str, dict[str, object]] = {}
    for contrast in TARGET_CONTRASTS:
        table = rna_dir / f"rna_d0_DESeq2_{contrast}.tsv"
        if not table.exists():
            continue
        with table.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                gene_id = strip_version(row["gene_id"])
                gene_name = id_to_name.get(gene_id, gene_id)
                slot = out.setdefault(gene_name, {"gene_id": gene_id, "gene_name": gene_name})
                slot[f"{contrast}_rna_log2FC"] = parse_float(row.get("log2FoldChange"))
                slot[f"{contrast}_rna_padj"] = parse_float(row.get("padj"))
                slot[f"{contrast}_rna_baseMean"] = parse_float(row.get("baseMean"))
    return out


def parse_float(value: str | None) -> float:
    if value is None or value == "" or value.upper() == "NA":
        return math.nan
    try:
        return float(value)
    except ValueError:
        return math.nan


def target_rna_direction(rna: dict[str, object], gene: str, contrast: str) -> str:
    row = rna.get(gene, {})
    lfc = row.get(f"{contrast}_rna_log2FC", math.nan)
    padj = row.get(f"{contrast}_rna_padj", math.nan)
    if not isinstance(lfc, float) or not isinstance(padj, float) or math.isnan(lfc) or math.isnan(padj):
        return "not_tested"
    if padj >= 0.05:
        return "ns"
    if lfc > 0:
        return "up"
    if lfc < 0:
        return "down"
    return "ns"


def add_sequence_features(peak_order: list[str], peaks: dict[str, dict[str, object]], fasta: Path) -> list[str]:
    fasta_peak_ids, seqs = parse_fasta(fasta)
    seq_by_peak = dict(zip(fasta_peak_ids, seqs))
    missing = []
    for peak_id in peak_order:
        seq = seq_by_peak.get(peak_id)
        if seq is None:
            missing.append(peak_id)
            continue
        canonical = [base for base in seq.upper() if base in {"A", "C", "G", "T"}]
        gc = (canonical.count("G") + canonical.count("C")) / len(canonical) if canonical else math.nan
        peaks[peak_id]["seq_length"] = len(canonical)
        peaks[peak_id]["gc_fraction"] = gc
    return missing


def add_nearest_tss(peaks: dict[str, dict[str, object]], genes: list[dict[str, object]]) -> None:
    by_chrom: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for gene in genes:
        if gene.get("gene_type") == "protein_coding":
            by_chrom[str(gene["chrom"])].append((int(gene["tss"]), str(gene["gene_name"])))
    for chrom in by_chrom:
        by_chrom[chrom].sort()

    for peak in peaks.values():
        chrom = str(peak["chrom"])
        midpoint = (int(peak["start"]) + int(peak["end"])) // 2
        tsses = by_chrom.get(chrom, [])
        if not tsses:
            peak["nearest_tss_distance"] = math.nan
            peak["nearest_tss_gene"] = ""
            continue
        idx = bisect.bisect_left(tsses, (midpoint, ""))
        candidates = []
        if idx < len(tsses):
            candidates.append(tsses[idx])
        if idx > 0:
            candidates.append(tsses[idx - 1])
        best_tss, best_gene = min(candidates, key=lambda x: abs(x[0] - midpoint))
        peak["nearest_tss_distance"] = abs(best_tss - midpoint)
        peak["nearest_tss_gene"] = best_gene


def link_target_peaks(
    peak_order: list[str],
    peaks: dict[str, dict[str, object]],
    genes: list[dict[str, object]],
    target_genes: set[str],
    gene_groups: dict[str, str],
    quadrant_genes: dict[str, set[str]],
    rna: dict[str, dict[str, object]],
    promoter_upstream: int,
    promoter_downstream: int,
    tss_window: int,
    fdr: float,
) -> tuple[list[dict[str, object]], dict[str, set[str]]]:
    target_gene_rows = [g for g in genes if str(g["gene_name"]) in target_genes]
    target_sets: dict[str, set[str]] = defaultdict(set)
    rows: list[dict[str, object]] = []

    for peak_id in peak_order:
        peak = peaks[peak_id]
        chrom = str(peak["chrom"])
        start = int(peak["start"])
        end = int(peak["end"])
        midpoint = (start + end) // 2

        links = []
        for gene in target_gene_rows:
            if str(gene["chrom"]) != chrom:
                continue
            promoter_start, promoter_end = promoter_interval(gene, promoter_upstream, promoter_downstream)
            prom_overlap = interval_overlap(start, end, promoter_start, promoter_end)
            body_overlap = interval_overlap(start, end, int(gene["start"]), int(gene["end"]))
            tss_dist = abs(midpoint - int(gene["tss"]))
            if prom_overlap > 0:
                link_class = "promoter"
            elif body_overlap > 0:
                link_class = "gene_body"
            elif tss_dist <= tss_window:
                link_class = f"tss_{tss_window // 1000}kb"
            else:
                continue
            links.append(
                {
                    "gene": str(gene["gene_name"]),
                    "gene_group": gene_groups.get(str(gene["gene_name"]), ""),
                    "link_class": link_class,
                    "target_tss_distance": tss_dist,
                    "promoter_overlap_bp": prom_overlap,
                    "gene_body_overlap_bp": body_overlap,
                }
            )

        if not links:
            continue

        for contrast in DA_TARGET_CONTRASTS:
            logfc = float(peak.get(f"{contrast}_logFC", math.nan))
            peak_fdr = float(peak.get(f"{contrast}_FDR", math.nan))
            if math.isnan(logfc) or math.isnan(peak_fdr) or peak_fdr >= fdr or logfc == 0:
                continue
            direction = "gain" if logfc > 0 else "loss"
            set_name = f"target_linked_{contrast}_{direction}"
            target_sets[set_name].add(peak_id)

            for link in links:
                gene = str(link["gene"])
                rna_dir = target_rna_direction(rna, gene, contrast)
                concordant = (direction == "gain" and rna_dir == "up") or (direction == "loss" and rna_dir == "down")
                if concordant:
                    target_sets[f"target_concordant_{contrast}_{direction}"].add(peak_id)
                if gene in quadrant_genes.get(contrast, set()):
                    target_sets[f"quadrant_gene_linked_{contrast}_{direction}"].add(peak_id)
                rows.append(
                    {
                        "set_name": set_name,
                        "peak_id": peak_id,
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "contrast": contrast,
                        "direction": direction,
                        "peak_logFC": logfc,
                        "peak_FDR": peak_fdr,
                        "gene": gene,
                        "gene_group": link["gene_group"],
                        "link_class": link["link_class"],
                        "target_tss_distance": link["target_tss_distance"],
                        "promoter_overlap_bp": link["promoter_overlap_bp"],
                        "gene_body_overlap_bp": link["gene_body_overlap_bp"],
                        "target_rna_direction": rna_dir,
                        "target_rna_concordant": concordant,
                        "present_in_supplied_quadrant": gene in quadrant_genes.get(contrast, set()),
                    }
                )
    return rows, target_sets


def quantile_bins(values: np.ndarray, n_bins: int) -> np.ndarray:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return np.zeros(values.shape, dtype=np.int16)
    quantiles = np.linspace(0, 1, n_bins + 1)[1:-1]
    edges = np.unique(np.quantile(finite, quantiles))
    if edges.size == 0:
        return np.zeros(values.shape, dtype=np.int16)
    clean = np.where(np.isfinite(values), values, np.nanmedian(finite))
    return np.searchsorted(edges, clean, side="right").astype(np.int16)


def make_feature_keys(
    peak_order: list[str], peaks: dict[str, dict[str, object]], contrast: str, n_bins: int
) -> dict[str, list[tuple[int, ...]]]:
    lengths = np.array([float(peaks[p].get("seq_length", math.nan)) for p in peak_order])
    gc = np.array([float(peaks[p].get("gc_fraction", math.nan)) for p in peak_order])
    logcpm = np.array([float(peaks[p].get(f"{contrast}_logCPM", math.nan)) for p in peak_order])
    dist = np.array([float(peaks[p].get("nearest_tss_distance", math.nan)) for p in peak_order])
    dist = np.log10(dist + 1)

    length_bins = quantile_bins(np.log2(lengths + 1), n_bins)
    gc_bins = quantile_bins(gc, n_bins)
    logcpm_bins = quantile_bins(logcpm, n_bins)
    dist_bins = quantile_bins(dist, n_bins)

    keys = {"strict": [], "no_dist": [], "gc_logcpm": [], "gc_only": []}
    for i in range(len(peak_order)):
        keys["strict"].append((int(length_bins[i]), int(gc_bins[i]), int(logcpm_bins[i]), int(dist_bins[i])))
        keys["no_dist"].append((int(length_bins[i]), int(gc_bins[i]), int(logcpm_bins[i])))
        keys["gc_logcpm"].append((int(gc_bins[i]), int(logcpm_bins[i])))
        keys["gc_only"].append((int(gc_bins[i]),))
    return keys


def build_match_indexes(
    candidate_indexes: set[int],
    target_indexes: set[int],
    feature_keys: dict[str, list[tuple[int, ...]]],
) -> dict[str, dict[tuple[int, ...], list[int]]]:
    indexes: dict[str, dict[tuple[int, ...], list[int]]] = {}
    usable = sorted(candidate_indexes - target_indexes)
    for mode, keys in feature_keys.items():
        by_key: dict[tuple[int, ...], list[int]] = defaultdict(list)
        for idx in usable:
            by_key[keys[idx]].append(idx)
        indexes[mode] = by_key
    return indexes


def matched_background(
    target_indexes: set[int],
    candidate_indexes: set[int],
    feature_keys: dict[str, list[tuple[int, ...]]],
    max_per_target: int,
) -> set[int]:
    indexes = build_match_indexes(candidate_indexes, target_indexes, feature_keys)
    selected: set[int] = set()
    for target_idx in sorted(target_indexes):
        for mode in ("strict", "no_dist", "gc_logcpm", "gc_only"):
            key = feature_keys[mode][target_idx]
            candidates = indexes[mode].get(key, [])
            if candidates:
                selected.update(candidates[:max_per_target])
                break
    return selected


def set_direction_from_name(set_name: str) -> tuple[str, str]:
    for contrast in TARGET_CONTRASTS:
        if contrast in set_name:
            if set_name.endswith("_gain"):
                return contrast, "gain"
            if set_name.endswith("_loss"):
                return contrast, "loss"
    return "", ""


def build_sets(
    peak_order: list[str],
    peaks: dict[str, dict[str, object]],
    target_sets: dict[str, set[str]],
    fdr: float,
) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for contrast in DA_TARGET_CONTRASTS:
        for direction in ("gain", "loss"):
            sign = 1 if direction == "gain" else -1
            selected = {
                peak_id
                for peak_id in peak_order
                if float(peaks[peak_id].get(f"{contrast}_FDR", math.nan)) < fdr
                and sign * float(peaks[peak_id].get(f"{contrast}_logFC", 0.0)) > 0
            }
            sets[f"global_{contrast}_{direction}"] = selected
    for name, values in target_sets.items():
        if values:
            sets[name] = values
    return sets


def candidate_background_for_set(
    set_name: str,
    peak_order: list[str],
    peaks: dict[str, dict[str, object]],
    fdr: float,
) -> tuple[str, set[str]]:
    contrast, direction = set_direction_from_name(set_name)
    all_peaks = set(peak_order)
    if set_name.startswith("global_"):
        return "matched_all_tested_non_set", all_peaks
    if contrast and direction:
        sign = 1 if direction == "gain" else -1
        same_da = {
            peak_id
            for peak_id in peak_order
            if float(peaks[peak_id].get(f"{contrast}_FDR", math.nan)) < fdr
            and sign * float(peaks[peak_id].get(f"{contrast}_logFC", 0.0)) > 0
        }
        return "matched_same_direction_DA", same_da
    return "matched_all_tested_non_set", all_peaks


def run_motif_enrichment(
    peak_order: list[str],
    seqs: list[str],
    sets: dict[str, set[str]],
    peaks: dict[str, dict[str, object]],
    motifs_path: Path,
    outdir: Path,
    fdr_cutoff: float,
    n_bins: int,
    max_background_per_peak: int,
    relative_threshold: float,
    pseudocount: float,
    motif_regex: str,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    peak_index = {peak_id: i for i, peak_id in enumerate(peak_order)}
    encoded, starts, lengths = encode_sequences(seqs)
    bg = background_freq(seqs)
    motif_filter = re.compile(motif_regex, re.IGNORECASE)
    motifs = [
        motif
        for motif in parse_meme(motifs_path)
        if motif_filter.search(motif["motif_id"]) or motif_filter.search(motif["motif_name"])
    ]

    feature_keys_by_contrast = {
        contrast: make_feature_keys(peak_order, peaks, contrast, n_bins) for contrast in DA_TARGET_CONTRASTS
    }

    set_indexes: dict[str, set[int]] = {
        name: {peak_index[p] for p in peak_ids if p in peak_index} for name, peak_ids in sets.items()
    }

    set_backgrounds: dict[str, set[int]] = {}
    set_summary: list[dict[str, object]] = []
    for set_name, target_indexes in set_indexes.items():
        contrast, _direction = set_direction_from_name(set_name)
        if contrast not in feature_keys_by_contrast:
            continue
        mode, candidate_peaks = candidate_background_for_set(set_name, peak_order, peaks, fdr_cutoff)
        candidate_indexes = {peak_index[p] for p in candidate_peaks if p in peak_index}
        bg_indexes = matched_background(
            target_indexes,
            candidate_indexes,
            feature_keys_by_contrast[contrast],
            max_background_per_peak,
        )
        if len(bg_indexes) < max(20, len(target_indexes)) and not set_name.startswith("global_"):
            all_indexes = set(range(len(peak_order)))
            bg_indexes = matched_background(
                target_indexes,
                all_indexes,
                feature_keys_by_contrast[contrast],
                max_background_per_peak,
            )
            mode = f"{mode}_fallback_all_tested"
        if not bg_indexes or not target_indexes:
            continue
        set_backgrounds[set_name] = bg_indexes
        set_summary.append(
            {
                "set_name": set_name,
                "contrast": contrast,
                "direction": set_direction_from_name(set_name)[1],
                "target_peaks": len(target_indexes),
                "matched_background_peaks": len(bg_indexes),
                "background_mode": mode,
                "background_per_target": len(bg_indexes) / len(target_indexes) if target_indexes else math.nan,
            }
        )

    rows: list[dict[str, object]] = []
    family_hits: dict[str, np.ndarray] = {}
    family_motif_counts: dict[str, int] = defaultdict(int)
    for idx, motif in enumerate(motifs, start=1):
        pwm, min_score, max_score = prepare_pwm(motif["matrix"], bg, pseudocount)
        hits = scan_pwm_presence(encoded, starts, lengths, pwm, min_score, max_score, relative_threshold)
        family = family_from_name(motif["motif_name"])
        if family != "Other":
            if family not in family_hits:
                family_hits[family] = np.zeros(len(peak_order), dtype=bool)
            family_hits[family] |= hits
            family_motif_counts[family] += 1
        for set_name, target_indexes in set_indexes.items():
            bg_indexes = set_backgrounds.get(set_name)
            if not bg_indexes:
                continue
            target_arr = np.array(sorted(target_indexes), dtype=np.int64)
            bg_arr = np.array(sorted(bg_indexes), dtype=np.int64)
            target_hits = int(hits[target_arr].sum())
            bg_hits = int(hits[bg_arr].sum())
            target_total = int(target_arr.size)
            bg_total = int(bg_arr.size)
            pvalue = fisher_enrichment_p(target_hits, target_total - target_hits, bg_hits, bg_total - bg_hits)
            odds = ((target_hits + 0.5) * (bg_total - bg_hits + 0.5)) / (
                (target_total - target_hits + 0.5) * (bg_hits + 0.5)
            )
            contrast, direction = set_direction_from_name(set_name)
            rows.append(
                {
                    "set_name": set_name,
                    "contrast": contrast,
                    "direction": direction,
                    "motif_id": motif["motif_id"],
                    "motif_name": motif["motif_name"],
                    "family": family_from_name(motif["motif_name"]),
                    "motif_width": len(motif["matrix"]),
                    "target_hits": target_hits,
                    "target_total": target_total,
                    "background_hits": bg_hits,
                    "background_total": bg_total,
                    "target_hit_fraction": target_hits / target_total if target_total else 0.0,
                    "background_hit_fraction": bg_hits / bg_total if bg_total else 0.0,
                    "odds_ratio_haldane": odds,
                    "log2_odds_ratio_haldane": math.log2(odds),
                    "pvalue_enrichment": pvalue,
                    "background_mode": next(
                        (x["background_mode"] for x in set_summary if x["set_name"] == set_name), ""
                    ),
                }
            )
        print(f"Scanned {idx}/{len(motifs)} motifs: {motif['motif_name']}", flush=True)

    for set_name in sorted({r["set_name"] for r in rows}):
        idxs = [i for i, row in enumerate(rows) if row["set_name"] == set_name]
        fdrs = bh_fdr([float(rows[i]["pvalue_enrichment"]) for i in idxs])
        for i, fdr_value in zip(idxs, fdrs):
            rows[i]["fdr_bh_within_set"] = fdr_value

    rows.sort(
        key=lambda r: (
            str(r["set_name"]),
            float(r.get("fdr_bh_within_set", 1.0)),
            float(r["pvalue_enrichment"]),
            -float(r["log2_odds_ratio_haldane"]),
        )
        )

    family_rows: list[dict[str, object]] = []
    for family, hits in family_hits.items():
        for set_name, target_indexes in set_indexes.items():
            bg_indexes = set_backgrounds.get(set_name)
            if not bg_indexes:
                continue
            target_arr = np.array(sorted(target_indexes), dtype=np.int64)
            bg_arr = np.array(sorted(bg_indexes), dtype=np.int64)
            target_hits = int(hits[target_arr].sum())
            bg_hits = int(hits[bg_arr].sum())
            target_total = int(target_arr.size)
            bg_total = int(bg_arr.size)
            pvalue = fisher_enrichment_p(target_hits, target_total - target_hits, bg_hits, bg_total - bg_hits)
            odds = ((target_hits + 0.5) * (bg_total - bg_hits + 0.5)) / (
                (target_total - target_hits + 0.5) * (bg_hits + 0.5)
            )
            contrast, direction = set_direction_from_name(set_name)
            family_rows.append(
                {
                    "set_name": set_name,
                    "contrast": contrast,
                    "direction": direction,
                    "family": family,
                    "n_family_motifs": family_motif_counts[family],
                    "target_hits": target_hits,
                    "target_total": target_total,
                    "background_hits": bg_hits,
                    "background_total": bg_total,
                    "target_hit_fraction": target_hits / target_total if target_total else 0.0,
                    "background_hit_fraction": bg_hits / bg_total if bg_total else 0.0,
                    "odds_ratio_haldane": odds,
                    "log2_odds_ratio_haldane": math.log2(odds),
                    "pvalue_enrichment": pvalue,
                    "background_mode": next(
                        (x["background_mode"] for x in set_summary if x["set_name"] == set_name), ""
                    ),
                }
            )

    for set_name in sorted({r["set_name"] for r in family_rows}):
        idxs = [i for i, row in enumerate(family_rows) if row["set_name"] == set_name]
        fdrs = bh_fdr([float(family_rows[i]["pvalue_enrichment"]) for i in idxs])
        for i, fdr_value in zip(idxs, fdrs):
            family_rows[i]["fdr_bh_within_set"] = fdr_value
    family_rows.sort(
        key=lambda r: (
            str(r["set_name"]),
            float(r.get("fdr_bh_within_set", 1.0)),
            float(r["pvalue_enrichment"]),
            -float(r["log2_odds_ratio_haldane"]),
        )
    )

    return rows, family_rows, set_summary


def best_family_rows(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    best = {}
    for row in rows:
        if row["family"] == "Other":
            continue
        key = (row["set_name"], row["family"])
        current = best.get(key)
        if current is None or (
            float(row["fdr_bh_within_set"]),
            float(row["pvalue_enrichment"]),
            -float(row["log2_odds_ratio_haldane"]),
        ) < (
            float(current["fdr_bh_within_set"]),
            float(current["pvalue_enrichment"]),
            -float(current["log2_odds_ratio_haldane"]),
        ):
            best[key] = row
    return sorted(best.values(), key=lambda r: (r["set_name"], r["family"]))


def motif_symbols(motif_name: str, gene_name_lookup: dict[str, str]) -> list[str]:
    raw_tokens = re.split(r"[^A-Za-z0-9]+", motif_name)
    out = []
    for token in raw_tokens:
        if len(token) < 2:
            continue
        gene = gene_name_lookup.get(token.upper())
        if gene and gene not in out:
            out.append(gene)
    return out


def build_tf_candidate_rows(
    rows: list[dict[str, object]],
    genes: list[dict[str, object]],
    rna: dict[str, dict[str, object]],
    enrichment_fdr: float,
) -> list[dict[str, object]]:
    lookup = {str(g["gene_name"]).upper(): str(g["gene_name"]) for g in genes}
    out = []
    for row in rows:
        if row["family"] == "Other" or float(row.get("fdr_bh_within_set", 1.0)) > enrichment_fdr:
            continue
        contrast = str(row["contrast"])
        direction = str(row["direction"])
        if not contrast:
            continue
        for tf_gene in motif_symbols(str(row["motif_name"]), lookup):
            rna_row = rna.get(tf_gene, {})
            lfc = rna_row.get(f"{contrast}_rna_log2FC", math.nan)
            padj = rna_row.get(f"{contrast}_rna_padj", math.nan)
            base_mean = rna_row.get(f"{contrast}_rna_baseMean", math.nan)
            if not isinstance(lfc, float):
                lfc = math.nan
            if not isinstance(padj, float):
                padj = math.nan
            if not isinstance(base_mean, float):
                base_mean = math.nan

            if math.isnan(lfc) or math.isnan(padj):
                support = "RNA_not_tested"
            elif padj >= 0.05:
                support = "RNA_not_DE"
            elif direction == "gain" and lfc > 0:
                support = "TF_RNA_up_with_open_peaks"
            elif direction == "loss" and lfc < 0:
                support = "TF_RNA_down_with_lost_peaks"
            else:
                support = "TF_RNA_opposite_peak_direction"

            out.append(
                {
                    "set_name": row["set_name"],
                    "contrast": contrast,
                    "direction": direction,
                    "family": row["family"],
                    "motif_name": row["motif_name"],
                    "motif_id": row["motif_id"],
                    "motif_log2OR": row["log2_odds_ratio_haldane"],
                    "motif_fdr": row["fdr_bh_within_set"],
                    "tf_gene": tf_gene,
                    "tf_rna_log2FC": lfc,
                    "tf_rna_padj": padj,
                    "tf_rna_baseMean": base_mean,
                    "expression_support": support,
                    "background_mode": row.get("background_mode", ""),
                }
            )
    out.sort(key=lambda r: (r["set_name"], r["family"], float(r["motif_fdr"]), r["tf_gene"]))
    return out


def write_table(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--edgeR-dir", default="results/atac_reanalysis/edgeR_no_WT3_KO2")
    parser.add_argument("--tfbs-dir", default="results/atac_tfbs/edgeR_no_WT3_KO2")
    parser.add_argument("--gtf", default="resources/gencode.vM25.annotation.gtf.gz")
    parser.add_argument("--rna-dir", default="results/rna_d0_deseq2_replicate_condition")
    parser.add_argument("--target-table", default="results/rna_d0_deseq2_replicate_condition/rna_d0_target_genes_DESeq2_compact.tsv")
    parser.add_argument("--quadrant-tables", nargs="*", default=["SuppTable_Integration_KO_vs_WT.tsv", "SuppTable_Integration_NLS_vs_WT.tsv"])
    parser.add_argument("--motifs", default="resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt")
    parser.add_argument("--outdir", default="results/deeper_motif_enrichment/edgeR_no_WT3_KO2")
    parser.add_argument("--da-fdr", type=float, default=0.05)
    parser.add_argument("--promoter-upstream", type=int, default=1000)
    parser.add_argument("--promoter-downstream", type=int, default=100)
    parser.add_argument("--tss-window", type=int, default=20000)
    parser.add_argument("--match-bins", type=int, default=5)
    parser.add_argument("--max-background-per-peak", type=int, default=20)
    parser.add_argument("--relative-threshold", type=float, default=0.90)
    parser.add_argument("--pseudocount", type=float, default=1e-4)
    parser.add_argument("--motif-regex", default=DEFAULT_REGEX)
    parser.add_argument("--candidate-fdr", type=float, default=0.10)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    target_genes, gene_groups, _target_ids = read_target_table(Path(args.target_table))
    target_gene_set = set(target_genes)
    quadrant_genes = read_quadrant_genes([Path(p) for p in args.quadrant_tables], target_gene_set)
    genes = parse_gtf_genes(Path(args.gtf))
    rna = read_rna_results(Path(args.rna_dir), genes)
    peak_order, peaks = read_edgeR_tables(Path(args.edgeR_dir))

    fasta_path = Path(args.tfbs_dir) / "tested_background_peaks.fa"
    fasta_peak_order, seqs = parse_fasta(fasta_path)
    fasta_seq_map = dict(zip(fasta_peak_order, seqs))
    peak_order = [p for p in peak_order if p in fasta_seq_map]
    seqs = [fasta_seq_map[p] for p in peak_order]
    add_sequence_features(peak_order, peaks, fasta_path)
    add_nearest_tss(peaks, genes)

    target_peak_rows, target_sets = link_target_peaks(
        peak_order,
        peaks,
        genes,
        target_gene_set,
        gene_groups,
        quadrant_genes,
        rna,
        args.promoter_upstream,
        args.promoter_downstream,
        args.tss_window,
        args.da_fdr,
    )

    sets = build_sets(peak_order, peaks, target_sets, args.da_fdr)
    enrichment_rows, family_enrichment_rows, set_summary = run_motif_enrichment(
        peak_order,
        seqs,
        sets,
        peaks,
        Path(args.motifs),
        outdir,
        args.da_fdr,
        args.match_bins,
        args.max_background_per_peak,
        args.relative_threshold,
        args.pseudocount,
        args.motif_regex,
    )
    family_rows = best_family_rows(enrichment_rows)
    candidate_rows = build_tf_candidate_rows(enrichment_rows, genes, rna, args.candidate_fdr)

    write_table(
        outdir / "target_linked_da_peaks.tsv",
        target_peak_rows,
        [
            "set_name",
            "peak_id",
            "chrom",
            "start",
            "end",
            "contrast",
            "direction",
            "peak_logFC",
            "peak_FDR",
            "gene",
            "gene_group",
            "link_class",
            "target_tss_distance",
            "promoter_overlap_bp",
            "gene_body_overlap_bp",
            "target_rna_direction",
            "target_rna_concordant",
            "present_in_supplied_quadrant",
        ],
    )
    write_table(
        outdir / "matched_set_summary.tsv",
        set_summary,
        [
            "set_name",
            "contrast",
            "direction",
            "target_peaks",
            "matched_background_peaks",
            "background_mode",
            "background_per_target",
        ],
    )
    write_table(
        outdir / "matched_motif_enrichment.tsv",
        enrichment_rows,
        [
            "set_name",
            "contrast",
            "direction",
            "motif_id",
            "motif_name",
            "family",
            "motif_width",
            "target_hits",
            "target_total",
            "background_hits",
            "background_total",
            "target_hit_fraction",
            "background_hit_fraction",
            "odds_ratio_haldane",
            "log2_odds_ratio_haldane",
            "pvalue_enrichment",
            "fdr_bh_within_set",
            "background_mode",
        ],
    )
    write_table(
        outdir / "matched_motif_enrichment_best_by_family.tsv",
        family_rows,
        [
            "set_name",
            "contrast",
            "direction",
            "motif_id",
            "motif_name",
            "family",
            "motif_width",
            "target_hits",
            "target_total",
            "background_hits",
            "background_total",
            "target_hit_fraction",
            "background_hit_fraction",
            "odds_ratio_haldane",
            "log2_odds_ratio_haldane",
            "pvalue_enrichment",
            "fdr_bh_within_set",
            "background_mode",
        ],
    )
    write_table(
        outdir / "matched_family_enrichment.tsv",
        family_enrichment_rows,
        [
            "set_name",
            "contrast",
            "direction",
            "family",
            "n_family_motifs",
            "target_hits",
            "target_total",
            "background_hits",
            "background_total",
            "target_hit_fraction",
            "background_hit_fraction",
            "odds_ratio_haldane",
            "log2_odds_ratio_haldane",
            "pvalue_enrichment",
            "fdr_bh_within_set",
            "background_mode",
        ],
    )
    write_table(
        outdir / "tf_candidate_rna_support.tsv",
        candidate_rows,
        [
            "set_name",
            "contrast",
            "direction",
            "family",
            "motif_name",
            "motif_id",
            "motif_log2OR",
            "motif_fdr",
            "tf_gene",
            "tf_rna_log2FC",
            "tf_rna_padj",
            "tf_rna_baseMean",
            "expression_support",
            "background_mode",
        ],
    )

    print(f"Wrote deeper motif enrichment to {outdir}")


if __name__ == "__main__":
    main()
