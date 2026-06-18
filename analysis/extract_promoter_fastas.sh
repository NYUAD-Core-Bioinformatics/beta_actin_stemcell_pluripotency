#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 /path/to/mm10.fa [results/promoter_enrichment]" >&2
  exit 1
fi

GENOME_FASTA="$1"
OUTDIR="${2:-results/promoter_enrichment}"
SUFFIX="1000up_100down_protein_coding"

bedtools getfasta \
  -s \
  -name \
  -fi "$GENOME_FASTA" \
  -bed "$OUTDIR/target_promoters_${SUFFIX}.bed" \
  -fo "$OUTDIR/target_promoters_${SUFFIX}.fa"

bedtools getfasta \
  -s \
  -name \
  -fi "$GENOME_FASTA" \
  -bed "$OUTDIR/background_promoters_${SUFFIX}.bed" \
  -fo "$OUTDIR/background_promoters_${SUFFIX}.fa"

echo "Wrote promoter FASTA files to $OUTDIR"
