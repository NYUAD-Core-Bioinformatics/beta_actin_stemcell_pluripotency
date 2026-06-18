#!/usr/bin/env bash
set -euo pipefail

# Run from the project root. This uses only QC-clean replicate BAMs:
# WT1/WT2/WT4, KO3/KO4, and NLS1/NLS2.

CORES="${CORES:-4}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib}"

GENOME="resources/Mus_musculus.GRCm38.dna.toplevel.fa"
GENOME_GZ="resources/Mus_musculus.GRCm38.dna.toplevel.fa.gz"
PEAKS="results/atac_reanalysis/consensus_peaks.bed"
MOTIFS="resources/H14CORE_meme_format.meme"
BAMDIR="results/atac_reanalysis/replicate_bams"
OUTDIR="results/footprinting/edgeR_no_WT3_KO2/tobias"
POOLED="${OUTDIR}/pooled_bams"
ATACORRECT="${OUTDIR}/atacorrect"
SCORES="${OUTDIR}/scorebigwig"

mkdir -p "${POOLED}" "${ATACORRECT}/WT" "${ATACORRECT}/KO" "${ATACORRECT}/NLS" "${SCORES}"

if [[ ! -s "${GENOME}" ]]; then
  gzip -dc "${GENOME_GZ}" > "${GENOME}"
fi

if [[ ! -s "${GENOME}.fai" ]]; then
  samtools faidx "${GENOME}"
fi

if [[ ! -s "${POOLED}/WT.clean.bam" ]]; then
  samtools merge -@ "${CORES}" -f "${POOLED}/WT.clean.bam" "${BAMDIR}/WT1.bam" "${BAMDIR}/WT2.bam" "${BAMDIR}/WT4.bam"
fi
if [[ ! -s "${POOLED}/KO.clean.bam" ]]; then
  samtools merge -@ "${CORES}" -f "${POOLED}/KO.clean.bam" "${BAMDIR}/KO3.bam" "${BAMDIR}/KO4.bam"
fi
if [[ ! -s "${POOLED}/NLS.clean.bam" ]]; then
  samtools merge -@ "${CORES}" -f "${POOLED}/NLS.clean.bam" "${BAMDIR}/NLS1.bam" "${BAMDIR}/NLS2.bam"
fi

for condition in WT KO NLS; do
  if [[ ! -s "${POOLED}/${condition}.clean.bam.bai" ]]; then
    samtools index -@ "${CORES}" "${POOLED}/${condition}.clean.bam"
  fi

  conda run -n rbio TOBIAS ATACorrect \
    --bam "${POOLED}/${condition}.clean.bam" \
    --genome "${GENOME}" \
    --peaks "${PEAKS}" \
    --outdir "${ATACORRECT}/${condition}" \
    --prefix "${condition}" \
    --cores "${CORES}"

  conda run -n rbio TOBIAS ScoreBigwig \
    --signal "${ATACORRECT}/${condition}/${condition}_corrected.bw" \
    --regions "${PEAKS}" \
    --output "${SCORES}/${condition}_footprints.bw" \
    --cores "${CORES}"
done

conda run -n rbio TOBIAS BINDetect \
  --signals "${SCORES}/WT_footprints.bw" "${SCORES}/KO_footprints.bw" "${SCORES}/NLS_footprints.bw" \
  --cond-names WT KO NLS \
  --motifs "${MOTIFS}" \
  --genome "${GENOME}" \
  --peaks "${PEAKS}" \
  --outdir "${OUTDIR}/bindetect_hocomoco" \
  --prefix hocomoco_core \
  --skip-excel \
  --cores "${CORES}"
