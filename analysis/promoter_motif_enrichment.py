#!/usr/bin/env python3
"""Run promoter motif enrichment from target/background FASTA files and JASPAR MEME motifs.

This is intentionally lightweight: it parses MEME position-frequency matrices, scans both
strands with a relative PWM score threshold, and tests motif presence/absence with a
one-sided Fisher exact test.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import re
from pathlib import Path


BASES = "ACGT"
RC = str.maketrans("ACGTacgt", "TGCAtgca")
DEFAULT_REGEX = r"STAT|KLF|SP[0-9]|TEAD|SRF|SMAD|CDX|HAND|PAX|TBX|BRACHYURY|YAP|MEF2|RUNX|FOS|JUN"


def parse_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def parse_meme(path: Path) -> list[dict]:
    motifs = []
    current = None
    rows_remaining = 0
    with open(path) as fh:
        for raw in fh:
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
                vals = [float(x) for x in line.split()[:4]]
                if len(vals) == 4:
                    current["matrix"].append(vals)
                    rows_remaining -= 1
    return [m for m in motifs if m["matrix"]]


def background_freq(seqs: dict[str, str]) -> dict[str, float]:
    counts = {b: 1.0 for b in BASES}
    for seq in seqs.values():
        for base in seq:
            if base in counts:
                counts[base] += 1.0
    total = sum(counts.values())
    return {b: counts[b] / total for b in BASES}


def prepare_pwm(matrix: list[list[float]], bg: dict[str, float], pseudocount: float) -> dict:
    width = len(matrix)
    pwm = []
    min_score = 0.0
    max_score = 0.0
    for row in matrix:
        adjusted = [(x + pseudocount) for x in row]
        total = sum(adjusted)
        probs = [x / total for x in adjusted]
        scores = [math.log2(probs[i] / bg[BASES[i]]) for i in range(4)]
        pwm.append(scores)
        min_score += min(scores)
        max_score += max(scores)
    return {"width": width, "scores": pwm, "min_score": min_score, "max_score": max_score}


def max_rel_score(seq: str, pwm: dict) -> float:
    width = pwm["width"]
    if len(seq) < width:
        return 0.0
    denom = pwm["max_score"] - pwm["min_score"]
    if denom <= 0:
        return 0.0

    def scan_one(s: str) -> float:
        best = -math.inf
        for i in range(0, len(s) - width + 1):
            score = 0.0
            ok = True
            window = s[i : i + width]
            for pos, base in enumerate(window):
                try:
                    base_idx = BASES.index(base)
                except ValueError:
                    ok = False
                    break
                score += pwm["scores"][pos][base_idx]
            if ok and score > best:
                best = score
        if best == -math.inf:
            return 0.0
        return (best - pwm["min_score"]) / denom

    rc_seq = seq.translate(RC)[::-1]
    return max(scan_one(seq), scan_one(rc_seq))


def fisher_enrichment_p(a: int, b: int, c: int, d: int) -> float:
    # One-sided Fisher exact p-value for enrichment in target sequences.
    n = a + b
    k = a + c
    total = a + b + c + d
    max_i = min(n, k)
    denom = math.comb(total, n)
    p = 0.0
    for i in range(a, max_i + 1):
        if k - i <= total - n:
            p += math.comb(k, i) * math.comb(total - k, n - i) / denom
    return min(p, 1.0)


def bh_fdr(pvalues: list[float]) -> list[float]:
    n = len(pvalues)
    order = sorted(range(n), key=lambda i: pvalues[i])
    fdr = [1.0] * n
    prev = 1.0
    for rank, idx in enumerate(reversed(order), start=1):
        original_rank = n - rank + 1
        val = pvalues[idx] * n / original_rank
        prev = min(prev, val)
        fdr[idx] = min(prev, 1.0)
    return fdr


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--target-fasta", required=True)
    parser.add_argument("--background-fasta", required=True)
    parser.add_argument("--motifs", default="resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt")
    parser.add_argument("--out", default="results/promoter_enrichment/generic_promoter_motif_enrichment.tsv")
    parser.add_argument("--relative-threshold", type=float, default=0.85)
    parser.add_argument("--pseudocount", type=float, default=1e-4)
    parser.add_argument(
        "--max-background",
        type=int,
        default=5000,
        help="Deterministically subsample background sequences for speed. Use 0 for all background sequences.",
    )
    parser.add_argument(
        "--motif-regex",
        default=DEFAULT_REGEX,
        help="Regex for motif names/IDs. Use '.' to scan every motif.",
    )
    args = parser.parse_args()

    target = parse_fasta(Path(args.target_fasta))
    background = parse_fasta(Path(args.background_fasta))
    if args.max_background and len(background) > args.max_background:
        ranked = sorted(
            background,
            key=lambda name: hashlib.sha256(name.encode("utf-8")).hexdigest(),
        )
        keep = set(ranked[: args.max_background])
        background = {name: seq for name, seq in background.items() if name in keep}
    all_seqs = {**target, **background}
    bg_freq = background_freq(all_seqs)

    motif_regex = re.compile(args.motif_regex, re.IGNORECASE)
    motifs = [
        m
        for m in parse_meme(Path(args.motifs))
        if motif_regex.search(m["motif_id"]) or motif_regex.search(m["motif_name"])
    ]

    rows = []
    for motif in motifs:
        pwm = prepare_pwm(motif["matrix"], bg_freq, args.pseudocount)
        target_hits = sum(max_rel_score(seq, pwm) >= args.relative_threshold for seq in target.values())
        background_hits = sum(max_rel_score(seq, pwm) >= args.relative_threshold for seq in background.values())
        target_misses = len(target) - target_hits
        background_misses = len(background) - background_hits
        p = fisher_enrichment_p(target_hits, target_misses, background_hits, background_misses)
        odds = ((target_hits + 0.5) * (background_misses + 0.5)) / (
            (target_misses + 0.5) * (background_hits + 0.5)
        )
        rows.append(
            {
                "motif_id": motif["motif_id"],
                "motif_name": motif["motif_name"],
                "motif_width": len(motif["matrix"]),
                "target_hits": target_hits,
                "target_total": len(target),
                "background_hits": background_hits,
                "background_total": len(background),
                "target_hit_fraction": target_hits / len(target) if target else 0,
                "background_hit_fraction": background_hits / len(background) if background else 0,
                "odds_ratio_haldane": odds,
                "log2_odds_ratio_haldane": math.log2(odds),
                "pvalue_enrichment": p,
            }
        )

    fdr = bh_fdr([r["pvalue_enrichment"] for r in rows]) if rows else []
    for row, q in zip(rows, fdr):
        row["fdr_bh"] = q

    rows.sort(key=lambda r: (r["fdr_bh"], r["pvalue_enrichment"], -r["log2_odds_ratio_haldane"]))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "motif_id",
        "motif_name",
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
        "fdr_bh",
    ]
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Scanned {len(motifs)} motifs against {len(target)} target and {len(background)} background sequences.")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
