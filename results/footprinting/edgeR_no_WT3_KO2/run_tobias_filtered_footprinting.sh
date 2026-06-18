#!/usr/bin/env bash
set -euo pipefail

# Candidate-family TOBIAS run from the project root.
# Uses QC-clean replicate BAMs only: WT1/WT2/WT4, KO3/KO4, NLS1/NLS2.

CORES="${CORES:-4}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp}"

GENOME="resources/Mus_musculus.GRCm38.dna.toplevel.fa"
GENOME_GZ="resources/Mus_musculus.GRCm38.dna.toplevel.fa.gz"
PEAKS="results/atac_reanalysis/consensus_peaks.bed"
MOTIFS="resources/H14CORE_candidate_mechanism_motifs.meme"
BAMDIR="results/atac_reanalysis/replicate_bams"
OUTDIR="results/footprinting/edgeR_no_WT3_KO2/tobias_filtered"
POOLED="${OUTDIR}/pooled_bams"
ATACORRECT="${OUTDIR}/atacorrect"
SCORES="${OUTDIR}/scorebigwig"
BINDETECT="${OUTDIR}/bindetect_candidate_hocomoco_compat"
SUMMARY="${OUTDIR}/summary"

mkdir -p "${POOLED}" "${ATACORRECT}/WT" "${ATACORRECT}/KO" "${ATACORRECT}/NLS" "${SCORES}"

if [[ ! -s "${MOTIFS}" ]]; then
  .venv/bin/python analysis/filter_meme_motifs.py \
    --motifs resources/H14CORE_meme_format.meme \
    --out "${MOTIFS}" \
    --manifest resources/H14CORE_candidate_mechanism_motifs.tsv
fi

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

  conda run -n rbio python analysis/run_tobias_fork.py ATACorrect \
    --bam "${POOLED}/${condition}.clean.bam" \
    --genome "${GENOME}" \
    --peaks "${PEAKS}" \
    --outdir "${ATACORRECT}/${condition}" \
    --prefix "${condition}" \
    --track-off uncorrected bias expected \
    --cores "${CORES}"

  conda run -n rbio python analysis/run_tobias_fork.py ScoreBigwig \
    --signal "${ATACORRECT}/${condition}/${condition}_corrected.bw" \
    --regions "${PEAKS}" \
    --output "${SCORES}/${condition}_footprints.bw" \
    --cores "${CORES}"
done

conda run -n rbio python analysis/run_tobias_fork.py BINDetect \
  --signals "${SCORES}/WT_footprints.bw" "${SCORES}/KO_footprints.bw" "${SCORES}/NLS_footprints.bw" \
  --cond-names WT KO NLS \
  --motifs "${MOTIFS}" \
  --genome "${GENOME}" \
  --peaks "${PEAKS}" \
  --outdir "${BINDETECT}" \
  --prefix candidate_hocomoco \
  --skip-excel \
  --cores "${CORES}"

.venv/bin/python analysis/summarize_tobias_bindetect.py \
  --results "${BINDETECT}/candidate_hocomoco_results.txt" \
  --manifest resources/H14CORE_candidate_mechanism_motifs.tsv \
  --outdir "${SUMMARY}"
