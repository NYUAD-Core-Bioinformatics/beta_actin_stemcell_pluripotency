#!/usr/bin/env bash
set -euo pipefail

THREADS="${THREADS:-4}"
MAPQ="${MAPQ:-30}"
OUTDIR="${OUTDIR:-results/atac_reanalysis}"
SAMPLES="${SAMPLES:-analysis/atac_reanalysis_samples.tsv}"
MACS="${MACS:-.venv/bin/macs3}"

REPBAM_DIR="${OUTDIR}/replicate_bams"
PEAK_DIR="${OUTDIR}/macs3_peaks"
COUNT_DIR="${OUTDIR}/counts"
LOG_DIR="${OUTDIR}/logs"

mkdir -p "${REPBAM_DIR}" "${PEAK_DIR}" "${COUNT_DIR}" "${LOG_DIR}"

echo "[1/5] Writing genome sizes from BAM header"
samtools view -H BAM/WT_1234_merged.bam \
  | awk 'BEGIN{FS="\t"; OFS="\t"} /^@SQ/{chrom=""; len=""; for(i=1;i<=NF;i++){if($i~/^SN:/) chrom=substr($i,4); if($i~/^LN:/) len=substr($i,4)}; if(chrom != "" && len != "") print chrom, len}' \
  > "${OUTDIR}/GRCm38_ensembl_bam.chrom.sizes"

echo "[2/5] Splitting merged BAMs by preserved read group and filtering usable ATAC pairs"
tail -n +2 "${SAMPLES}" | while IFS=$'\t' read -r sample_id condition replicate merged_bam read_group_id read_group_sample; do
  out_bam="${REPBAM_DIR}/${sample_id}.bam"
  if [[ ! -s "${out_bam}" ]]; then
    echo "  - ${sample_id}: ${read_group_id} from ${merged_bam}"
    samtools view -@ "${THREADS}" -b -r "${read_group_id}" -f 2 -F 1804 -q "${MAPQ}" -o "${out_bam}" "${merged_bam}"
  fi
  if [[ ! -s "${out_bam}.bai" ]]; then
    samtools index -@ "${THREADS}" "${out_bam}"
  fi
done

echo "[3/5] Calling per-replicate ATAC peaks with MACS3 BAMPE"
tail -n +2 "${SAMPLES}" | while IFS=$'\t' read -r sample_id condition replicate merged_bam read_group_id read_group_sample; do
  peak_file="${PEAK_DIR}/${sample_id}_peaks.narrowPeak"
  if [[ ! -s "${peak_file}" ]]; then
    echo "  - ${sample_id}"
    "${MACS}" callpeak \
      -t "${REPBAM_DIR}/${sample_id}.bam" \
      -f BAMPE \
      -g mm \
      -n "${sample_id}" \
      --outdir "${PEAK_DIR}" \
      -q 0.01 \
      --keep-dup all \
      2> "${LOG_DIR}/${sample_id}.macs3.log"
  fi
done

echo "[4/5] Building canonical-chromosome consensus peak set"
cat "${PEAK_DIR}"/*_peaks.narrowPeak \
  | awk 'BEGIN{OFS="\t"} $1 ~ /^([1-9]|1[0-9]|X|Y)$/ {print $1, $2, $3}' \
  | bedtools sort -g "${OUTDIR}/GRCm38_ensembl_bam.chrom.sizes" \
  | bedtools merge -i - \
  | awk 'BEGIN{OFS="\t"} {print $1, $2, $3, "peak_" NR}' \
  > "${OUTDIR}/consensus_peaks.bed"

echo "[5/5] Counting properly paired MAPQ>=${MAPQ} fragments over consensus peaks"
tail -n +2 "${SAMPLES}" | while IFS=$'\t' read -r sample_id condition replicate merged_bam read_group_id read_group_sample; do
  out_counts="${COUNT_DIR}/${sample_id}.fragment_counts.tsv"
  if [[ ! -s "${out_counts}" ]]; then
    echo "  - ${sample_id}"
    samtools view -@ "${THREADS}" -f 2 -F 1804 -q "${MAPQ}" "${REPBAM_DIR}/${sample_id}.bam" \
      | awk 'BEGIN{FS="\t"; OFS="\t"} $3 ~ /^([1-9]|1[0-9]|X|Y)$/ && $7 == "=" && $9 > 0 {print $3, $4 - 1, $4 - 1 + $9}' \
      | bedtools intersect -sorted -g "${OUTDIR}/GRCm38_ensembl_bam.chrom.sizes" -c -a "${OUTDIR}/consensus_peaks.bed" -b - \
      | awk 'BEGIN{OFS="\t"} {print $4, $5}' \
      > "${out_counts}"
  fi
done

header="peak_id"
while IFS=$'\t' read -r sample_id condition replicate merged_bam read_group_id read_group_sample; do
  header="${header}\t${sample_id}"
done < <(tail -n +2 "${SAMPLES}")
counts_matrix="${COUNT_DIR}/consensus_fragment_counts.tsv"
printf "%b\n" "${header}" > "${counts_matrix}"
paste $(tail -n +2 "${SAMPLES}" | awk -v d="${COUNT_DIR}" 'BEGIN{ORS=" "} {print d "/" $1 ".fragment_counts.tsv"}') \
  | awk 'BEGIN{FS=OFS="\t"} {printf "%s", $1; for(i=2;i<=NF;i+=2) printf OFS $i; printf "\n"}' \
  >> "${counts_matrix}"

echo "Done: ${OUTDIR}"
