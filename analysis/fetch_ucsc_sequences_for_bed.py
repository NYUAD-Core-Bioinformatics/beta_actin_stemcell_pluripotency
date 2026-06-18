#!/usr/bin/env python3
"""Fetch mm10 interval sequences from the UCSC genome API for a BED file.

This is a targeted alternative to downloading the full genome FASTA. It supports
deterministic subsampling for large background BED files and writes strand-aware FASTA.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def read_bed(path: Path) -> list[dict]:
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            rows.append(
                {
                    "chrom": fields[0],
                    "start": int(fields[1]),
                    "end": int(fields[2]),
                    "name": fields[3] if len(fields) > 3 else f"{fields[0]}:{fields[1]}-{fields[2]}",
                    "strand": fields[5] if len(fields) > 5 else "+",
                }
            )
    return rows


def deterministic_subset(rows: list[dict], max_records: int) -> list[dict]:
    if max_records <= 0 or len(rows) <= max_records:
        return rows
    return sorted(
        rows,
        key=lambda r: hashlib.sha256(f"{r['name']}|{r['chrom']}|{r['start']}|{r['end']}".encode()).hexdigest(),
    )[:max_records]


def wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def fetch_sequence(row: dict, genome: str, retries: int = 3, sleep_seconds: float = 0.4) -> tuple[dict, str]:
    params = {
        "genome": genome,
        "chrom": row["chrom"],
        "start": str(row["start"]),
        "end": str(row["end"]),
    }
    url = "https://api.genome.ucsc.edu/getData/sequence?" + urllib.parse.urlencode(params, safe=":")
    last_error = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "codex-promoter-tfbs/1.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            seq = data["dna"].upper()
            if row["strand"] == "-":
                seq = seq.translate(RC)[::-1]
            return row, seq
        except Exception as exc:  # pragma: no cover - retry path
            last_error = exc
            time.sleep(sleep_seconds * attempt)
    raise RuntimeError(f"Failed to fetch {row}: {last_error}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bed", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--genome", default="mm10")
    parser.add_argument("--max-records", type=int, default=0, help="0 means fetch all records.")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()

    rows = deterministic_subset(read_bed(Path(args.bed)), args.max_records)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = [pool.submit(fetch_sequence, row, args.genome) for row in rows]
        for i, fut in enumerate(concurrent.futures.as_completed(futures), start=1):
            row, seq = fut.result()
            results.append((row, seq))
            if i % 100 == 0 or i == len(futures):
                print(f"Fetched {i}/{len(futures)} sequences")

    order = {r["name"]: idx for idx, r in enumerate(rows)}
    results.sort(key=lambda item: order[item[0]["name"]])
    with open(out, "w") as fh:
        for row, seq in results:
            fh.write(f">{row['name']}|{row['chrom']}:{row['start']}-{row['end']}({row['strand']})\n")
            fh.write(wrap(seq))
            fh.write("\n")

    print(f"Wrote {len(results)} sequences to {out}")


if __name__ == "__main__":
    main()
