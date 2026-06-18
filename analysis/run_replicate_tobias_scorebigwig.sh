#!/usr/bin/env bash
set -euo pipefail

# Generate per-replicate TOBIAS footprint-score bigWigs for the QC-clean ATAC set.
# Run from the project root.

CORES="${CORES:-4}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/pg_mpl}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp/pg_xdg}"

GENOME="resources/Mus_musculus.GRCm38.dna.toplevel.fa"
GENOME_GZ="resources/Mus_musculus.GRCm38.dna.toplevel.fa.gz"
PEAKS="results/atac_reanalysis/consensus_peaks.bed"
BAMDIR="results/atac_reanalysis/replicate_bams"
OUTDIR="results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions"
ATACORRECT="${OUTDIR}/atacorrect"
SCORES="${OUTDIR}/scorebigwig"
METADATA="${OUTDIR}/replicate_footprint_metadata.tsv"
TARGET_PEAKS="${OUTDIR}/target_tss20kb_unique_peaks.bed"

mkdir -p "${ATACORRECT}" "${SCORES}" "${OUTDIR}"

if [[ ! -s "${GENOME}" ]]; then
  gzip -dc "${GENOME_GZ}" > "${GENOME}"
fi

if [[ ! -s "${GENOME}.fai" ]]; then
  samtools faidx "${GENOME}"
fi

if [[ ! -s "${TARGET_PEAKS}" ]]; then
  awk -F '\t' 'NR > 1 {print $4 "\t" $5 "\t" $6 "\t" $3}' \
    results/target_regulatory_neighborhood_20kb/target_tss20kb_peak_links.tsv \
    | sort -k1,1 -k2,2n -k3,3n -u > "${TARGET_PEAKS}"
fi

cat > "${METADATA}" <<'EOF'
sample_id	condition	replicate	bam	footprint_bw
WT1	WT	1	results/atac_reanalysis/replicate_bams/WT1.bam	results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/scorebigwig/WT1_footprints.bw
WT2	WT	2	results/atac_reanalysis/replicate_bams/WT2.bam	results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/scorebigwig/WT2_footprints.bw
WT4	WT	4	results/atac_reanalysis/replicate_bams/WT4.bam	results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/scorebigwig/WT4_footprints.bw
KO3	KO	3	results/atac_reanalysis/replicate_bams/KO3.bam	results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/scorebigwig/KO3_footprints.bw
KO4	KO	4	results/atac_reanalysis/replicate_bams/KO4.bam	results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/scorebigwig/KO4_footprints.bw
NLS1	NLS	1	results/atac_reanalysis/replicate_bams/NLS1.bam	results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/scorebigwig/NLS1_footprints.bw
NLS2	NLS	2	results/atac_reanalysis/replicate_bams/NLS2.bam	results/footprinting/edgeR_no_WT3_KO2/tobias_replicate_target_regions/scorebigwig/NLS2_footprints.bw
EOF

tail -n +2 "${METADATA}" | while IFS=$'\t' read -r sample_id condition replicate bam footprint_bw; do
  sample_atacorrect="${ATACORRECT}/${sample_id}"
  corrected_bw="${sample_atacorrect}/${sample_id}_corrected.bw"
  mkdir -p "${sample_atacorrect}"

  if [[ ! -s "${bam}.bai" ]]; then
    samtools index -@ "${CORES}" "${bam}"
  fi

  if [[ ! -s "${corrected_bw}" ]]; then
    conda run -n rbio python analysis/run_tobias_fork.py ATACorrect \
      --bam "${bam}" \
      --genome "${GENOME}" \
      --peaks "${PEAKS}" \
      --regions-out "${TARGET_PEAKS}" \
      --outdir "${sample_atacorrect}" \
      --prefix "${sample_id}" \
      --track-off uncorrected bias expected \
      --cores "${CORES}" \
      --verbosity 2
  fi

  if [[ ! -s "${footprint_bw}" ]]; then
    conda run -n rbio python analysis/run_tobias_fork.py ScoreBigwig \
      --signal "${corrected_bw}" \
      --regions "${TARGET_PEAKS}" \
      --output "${footprint_bw}" \
      --cores "${CORES}" \
      --verbosity 2
  fi
done

echo "Wrote per-replicate TOBIAS footprint tracks to ${OUTDIR}"
