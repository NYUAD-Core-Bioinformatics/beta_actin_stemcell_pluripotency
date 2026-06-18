#!/usr/bin/env python3
"""Motif enrichment over ATAC peak sets using JASPAR MEME PWMs.

This scans each consensus peak sequence once per motif, then evaluates motif
presence/absence enrichment for each DA peak set against all tested peaks.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom


BASES = "ACGT"
RC_INDEX = np.array([3, 2, 1, 0], dtype=np.int64)
DEFAULT_REGEX = r"STAT|KLF|(?<![A-Z0-9])SP[1-9](?![0-9])|TEAD|SRF|SMAD|CDX|HAND|PAX|TBX|BRACHYURY|YAP|MEF2|RUNX|FOS|JUN"


def parse_fasta(path: Path):
    names = []
    seqs = []
    name = None
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    names.append(name.split("|", 1)[0])
                    seqs.append("".join(parts).upper())
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
        if name is not None:
            names.append(name.split("|", 1)[0])
            seqs.append("".join(parts).upper())
    return names, seqs


def parse_meme(path: Path):
    motifs = []
    current = None
    rows_remaining = 0
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("MOTIF "):
                parts = line.split(maxsplit=2)
                motif_id = parts[1]
                name = parts[2] if len(parts) > 2 else motif_id
                current = {"motif_id": motif_id, "motif_name": name, "matrix": []}
                motifs.append(current)
                rows_remaining = 0
                continue
            if current is not None and line.startswith("letter-probability matrix:"):
                match = re.search(r"\bw=\s*(\d+)", line)
                rows_remaining = int(match.group(1)) if match else 0
                continue
            if current is not None and rows_remaining > 0:
                values = [float(x) for x in line.split()[:4]]
                if len(values) == 4:
                    current["matrix"].append(values)
                    rows_remaining -= 1
    return [m for m in motifs if m["matrix"]]


def encode_sequences(seqs):
    table = np.full(256, 4, dtype=np.uint8)
    for i, base in enumerate(b"ACGTacgt"):
        table[base] = i % 4
    max_width_pad = 64
    encoded_parts = []
    starts = np.empty(len(seqs), dtype=np.int64)
    lengths = np.empty(len(seqs), dtype=np.int32)
    cursor = 0
    spacer = np.full(max_width_pad, 4, dtype=np.uint8)
    for i, seq in enumerate(seqs):
        arr = table[np.frombuffer(seq.encode("ascii", errors="ignore"), dtype=np.uint8)]
        starts[i] = cursor
        lengths[i] = len(arr)
        encoded_parts.append(arr)
        encoded_parts.append(spacer)
        cursor += len(arr) + len(spacer)
    encoded = np.concatenate(encoded_parts) if encoded_parts else np.array([], dtype=np.uint8)
    return encoded, starts, lengths


def background_freq(seqs):
    counts = np.ones(4, dtype=np.float64)
    for seq in seqs:
        for base in seq:
            idx = BASES.find(base)
            if idx >= 0:
                counts[idx] += 1.0
    return counts / counts.sum()


def prepare_pwm(matrix, bg, pseudocount):
    mat = np.array(matrix, dtype=np.float64)
    mat = mat + pseudocount
    mat = mat / mat.sum(axis=1, keepdims=True)
    pwm = np.log2(mat / bg.reshape(1, 4)).astype(np.float32)
    min_score = pwm.min(axis=1).sum()
    max_score = pwm.max(axis=1).sum()
    return pwm, float(min_score), float(max_score)


def scan_pwm_presence(encoded, starts, lengths, pwm, min_score, max_score, threshold):
    width = pwm.shape[0]
    n_windows = len(encoded) - width + 1
    if n_windows <= 0 or max_score <= min_score:
        return np.zeros(len(starts), dtype=bool)

    def best_by_sequence(matrix):
        scores = np.zeros(n_windows, dtype=np.float32)
        valid = np.ones(n_windows, dtype=bool)
        tmp = np.empty(n_windows, dtype=np.float32)
        for pos in range(width):
            codes = encoded[pos : pos + n_windows]
            valid &= codes < 4
            score_lookup = np.zeros(5, dtype=np.float32)
            score_lookup[:4] = matrix[pos]
            np.take(score_lookup, codes, out=tmp)
            scores += tmp
        scores[~valid] = -np.inf
        scores -= min_score
        scores /= max_score - min_score
        best = np.maximum.reduceat(scores, starts)
        too_short = lengths < width
        if np.any(too_short):
            best[too_short] = 0.0
        return best

    fwd = best_by_sequence(pwm)
    rc_pwm = pwm[::-1, :][:, RC_INDEX]
    rev = best_by_sequence(rc_pwm)
    return np.maximum(fwd, rev) >= threshold


def fisher_enrichment_p(a, b, c, d):
    n = a + b
    k = a + c
    total = a + b + c + d
    return float(hypergeom.sf(a - 1, total, k, n))


def bh_fdr(pvalues):
    n = len(pvalues)
    order = sorted(range(n), key=lambda i: pvalues[i])
    fdr = [1.0] * n
    prev = 1.0
    for rank, idx in enumerate(reversed(order), start=1):
        original_rank = n - rank + 1
        value = pvalues[idx] * n / original_rank
        prev = min(prev, value)
        fdr[idx] = min(prev, 1.0)
    return fdr


def family_from_name(name):
    y = name.upper()
    if re.search(r"KLF|(?<![A-Z0-9])SP[1-9](?![0-9])", y):
        return "KLF/SP"
    if "PAX" in y:
        return "PAX"
    if re.search(r"TEAD|YAP", y):
        return "TEAD/YAP"
    if "SMAD" in y:
        return "SMAD"
    if "SRF" in y:
        return "SRF"
    if re.search(r"TBX|TBXT|BRACHYURY", y):
        return "T-box"
    if "CDX" in y:
        return "CDX"
    if "HAND" in y:
        return "HAND"
    if re.search(r"FOS|JUN|AP-1", y):
        return "AP-1"
    if "RUNX" in y:
        return "RUNX"
    if "MEF2" in y:
        return "MEF2"
    if "STAT" in y:
        return "STAT"
    return "Other"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True, help="FASTA for all tested background peaks")
    parser.add_argument("--membership", required=True, help="set_name/peak_id membership TSV")
    parser.add_argument("--motifs", default="resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt")
    parser.add_argument("--out", required=True)
    parser.add_argument("--relative-threshold", type=float, default=0.90)
    parser.add_argument("--pseudocount", type=float, default=1e-4)
    parser.add_argument("--motif-regex", default=DEFAULT_REGEX)
    args = parser.parse_args()

    peak_ids, seqs = parse_fasta(Path(args.fasta))
    peak_index = {peak_id: i for i, peak_id in enumerate(peak_ids)}
    encoded, starts, lengths = encode_sequences(seqs)
    bg = background_freq(seqs)

    sets = defaultdict(list)
    with Path(args.membership).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row["peak_id"] in peak_index:
                sets[row["set_name"]].append(peak_index[row["peak_id"]])
    set_masks = {}
    for set_name, indexes in sets.items():
        mask = np.zeros(len(peak_ids), dtype=bool)
        mask[np.array(indexes, dtype=np.int64)] = True
        set_masks[set_name] = mask

    motif_regex = re.compile(args.motif_regex, re.IGNORECASE)
    motifs = [
        motif
        for motif in parse_meme(Path(args.motifs))
        if motif_regex.search(motif["motif_id"]) or motif_regex.search(motif["motif_name"])
    ]

    rows = []
    for idx, motif in enumerate(motifs, start=1):
        pwm, min_score, max_score = prepare_pwm(motif["matrix"], bg, args.pseudocount)
        hits = scan_pwm_presence(encoded, starts, lengths, pwm, min_score, max_score, args.relative_threshold)
        total_hits = int(hits.sum())
        for set_name, mask in set_masks.items():
            target_total = int(mask.sum())
            target_hits = int((hits & mask).sum())
            background_total = len(peak_ids) - target_total
            background_hits = total_hits - target_hits
            target_misses = target_total - target_hits
            background_misses = background_total - background_hits
            pvalue = fisher_enrichment_p(target_hits, target_misses, background_hits, background_misses)
            odds = ((target_hits + 0.5) * (background_misses + 0.5)) / (
                (target_misses + 0.5) * (background_hits + 0.5)
            )
            rows.append(
                {
                    "set_name": set_name,
                    "motif_id": motif["motif_id"],
                    "motif_name": motif["motif_name"],
                    "family": family_from_name(motif["motif_name"]),
                    "motif_width": len(motif["matrix"]),
                    "target_hits": target_hits,
                    "target_total": target_total,
                    "background_hits": background_hits,
                    "background_total": background_total,
                    "target_hit_fraction": target_hits / target_total if target_total else 0,
                    "background_hit_fraction": background_hits / background_total if background_total else 0,
                    "odds_ratio_haldane": odds,
                    "log2_odds_ratio_haldane": math.log2(odds),
                    "pvalue_enrichment": pvalue,
                }
            )
        print(f"Scanned {idx}/{len(motifs)} motifs: {motif['motif_name']}", flush=True)

    for set_name in sorted(set_masks):
        idxs = [i for i, row in enumerate(rows) if row["set_name"] == set_name]
        fdrs = bh_fdr([rows[i]["pvalue_enrichment"] for i in idxs])
        for i, fdr in zip(idxs, fdrs):
            rows[i]["fdr_bh_within_set"] = fdr

    rows.sort(key=lambda r: (r["set_name"], r["fdr_bh_within_set"], r["pvalue_enrichment"], -r["log2_odds_ratio_haldane"]))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "set_name",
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
    ]
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
