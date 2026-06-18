#!/usr/bin/env python3
"""Filter a MEME motif file by motif id/name regex while preserving blocks."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

from atac_motif_enrichment import DEFAULT_REGEX, family_from_name


def parse_meme_blocks(path: Path) -> tuple[list[str], list[tuple[str, str, list[str]]]]:
    header: list[str] = []
    motifs: list[tuple[str, str, list[str]]] = []
    current: list[str] | None = None
    motif_id = ""
    motif_name = ""

    with path.open() as handle:
        for raw in handle:
            if raw.startswith("MOTIF "):
                if current is not None:
                    motifs.append((motif_id, motif_name, current))
                parts = raw.strip().split(maxsplit=2)
                motif_id = parts[1]
                motif_name = parts[2] if len(parts) > 2 else motif_id
                current = [raw]
            elif current is None:
                header.append(raw)
            else:
                current.append(raw)

    if current is not None:
        motifs.append((motif_id, motif_name, current))
    return header, motifs


def write_manifest(path: Path, rows: list[dict[str, str]]) -> None:
    fields = ["motif_id", "motif_name", "family"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--motifs", required=True, help="Input MEME motif file")
    parser.add_argument("--out", required=True, help="Filtered MEME output")
    parser.add_argument("--manifest", help="Optional TSV manifest of retained motifs")
    parser.add_argument("--regex", default=DEFAULT_REGEX, help="Case-insensitive motif id/name regex")
    args = parser.parse_args()

    motif_regex = re.compile(args.regex, re.IGNORECASE)
    header, motifs = parse_meme_blocks(Path(args.motifs))
    retained = [
        (motif_id, motif_name, block)
        for motif_id, motif_name, block in motifs
        if motif_regex.search(motif_id) or motif_regex.search(motif_name)
    ]

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as handle:
        handle.writelines(header)
        for _, _, block in retained:
            if handle.tell() and not str(block[0]).startswith("\n"):
                pass
            handle.writelines(block)

    if args.manifest:
        rows = [
            {"motif_id": motif_id, "motif_name": motif_name, "family": family_from_name(motif_name)}
            for motif_id, motif_name, _ in retained
        ]
        write_manifest(Path(args.manifest), rows)

    print(f"Retained {len(retained)} of {len(motifs)} motifs in {out}")


if __name__ == "__main__":
    main()
