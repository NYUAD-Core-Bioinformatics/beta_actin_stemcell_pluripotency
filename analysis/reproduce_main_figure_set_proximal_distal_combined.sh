#!/usr/bin/env bash
set -euo pipefail

# Reproduce results/main_figure_set/main_figure_set_proximal_distal_combined.pdf
# from raw ATAC BAM files and GEO RNA-seq D0 raw counts.
#
# Default usage from the repository root:
#   bash analysis/reproduce_main_figure_set_proximal_distal_combined.sh
#
# Common overrides:
#   CONDA_ENV=rbio bash analysis/reproduce_main_figure_set_proximal_distal_combined.sh
#   USE_CONDA_RUN=0 bash analysis/reproduce_main_figure_set_proximal_distal_combined.sh
#   RUN_FOOTPRINTING=0 bash analysis/reproduce_main_figure_set_proximal_distal_combined.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${PROJECT_ROOT}"

CONDA_ENV="${CONDA_ENV:-pg-regulatory-analysis}"
USE_CONDA_RUN="${USE_CONDA_RUN:-1}"
PYTHON_BIN="${PYTHON_BIN:-python}"
RSCRIPT_BIN="${RSCRIPT_BIN:-Rscript}"
THREADS="${THREADS:-8}"
CORES="${CORES:-${THREADS}}"
MACS="${MACS:-macs3}"
RUN_FOOTPRINTING="${RUN_FOOTPRINTING:-1}"

RNA_RAW_TAR="${RNA_RAW_TAR:-data_external/GSE327304_RAW.tar}"
if [[ ! -s "${RNA_RAW_TAR}" && -s "/private/tmp/GSE327304_RAW.tar" ]]; then
  RNA_RAW_TAR="/private/tmp/GSE327304_RAW.tar"
fi

GENOME_FASTA="${GENOME_FASTA:-resources/Mus_musculus.GRCm38.dna.toplevel.fa}"
GENOME_FASTA_GZ="${GENOME_FASTA_GZ:-resources/Mus_musculus.GRCm38.dna.toplevel.fa.gz}"
GTF="${GTF:-resources/gencode.vM25.annotation.gtf.gz}"
JASPAR_MOTIFS="${JASPAR_MOTIFS:-resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt}"
HOCOMOCO_MOTIFS="${HOCOMOCO_MOTIFS:-resources/H14CORE_meme_format.meme}"
HOCOMOCO_CLUSTERS="${HOCOMOCO_CLUSTERS:-resources/H14CORE-CLUSTERED_cluster_list.tsv}"
HOCOMOCO_CANDIDATE_MOTIFS="${HOCOMOCO_CANDIDATE_MOTIFS:-resources/H14CORE_candidate_mechanism_motifs.meme}"
HOCOMOCO_CANDIDATE_MANIFEST="${HOCOMOCO_CANDIDATE_MANIFEST:-resources/H14CORE_candidate_mechanism_motifs.tsv}"

ATAC_OUTDIR="results/atac_reanalysis"
ATAC_EDGE_ALL="${ATAC_OUTDIR}/edgeR"
ATAC_EDGE_QC="${ATAC_OUTDIR}/edgeR_no_WT3_KO2"
ATAC_TFBS_DIR="results/atac_tfbs/edgeR_no_WT3_KO2"
PROMOTER_DIR="results/promoter_enrichment"
RNA_OUTDIR="results/rna_d0_deseq2_replicate_condition"
HOCOMOCO_ENRICH_DIR="results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2"
FOOTPRINT_DIR="results/footprinting/edgeR_no_WT3_KO2/tobias_filtered"
REGIONAL_FOOTPRINT_DIR="${FOOTPRINT_DIR}/regional_target_summaries"

info() {
  printf "\n[%s] %s\n" "$(date "+%Y-%m-%d %H:%M:%S")" "$*"
}

require_file() {
  local path="$1"
  if [[ ! -s "${path}" ]]; then
    printf "Missing required file: %s\n" "${path}" >&2
    exit 1
  fi
}

run_py() {
  if [[ "${USE_CONDA_RUN}" == "1" ]]; then
    conda run -n "${CONDA_ENV}" python "$@"
  else
    "${PYTHON_BIN}" "$@"
  fi
}

run_r() {
  if [[ "${USE_CONDA_RUN}" == "1" ]]; then
    conda run -n "${CONDA_ENV}" Rscript "$@"
  else
    "${RSCRIPT_BIN}" "$@"
  fi
}

run_atac_edger() {
  local result_dir="$1"
  local exclude_samples="${2:-}"
  if [[ "${USE_CONDA_RUN}" == "1" ]]; then
    OUTDIR="${ATAC_OUTDIR}" EDGE_R_RESULT_DIR="${result_dir}" EXCLUDE_SAMPLES="${exclude_samples}" \
      conda run -n "${CONDA_ENV}" Rscript analysis/differential_atac_edgeR.R
  else
    OUTDIR="${ATAC_OUTDIR}" EDGE_R_RESULT_DIR="${result_dir}" EXCLUDE_SAMPLES="${exclude_samples}" \
      "${RSCRIPT_BIN}" analysis/differential_atac_edgeR.R
  fi
}

ensure_genome_fasta() {
  if [[ ! -s "${GENOME_FASTA}" ]]; then
    require_file "${GENOME_FASTA_GZ}"
    info "Inflating genome FASTA from ${GENOME_FASTA_GZ}"
    gzip -dc "${GENOME_FASTA_GZ}" > "${GENOME_FASTA}"
  fi
  if [[ ! -s "${GENOME_FASTA}.fai" ]]; then
    samtools faidx "${GENOME_FASTA}"
  fi
}

preflight() {
  info "Checking required inputs"
  require_file "${RNA_RAW_TAR}"
  require_file "BAM/WT_1234_merged.bam"
  require_file "BAM/KO_234_merged.bam"
  require_file "BAM/NLS_12_merged.bam"
  require_file "analysis/atac_reanalysis_samples.tsv"
  require_file "${GTF}"
  require_file "${JASPAR_MOTIFS}"
  require_file "${HOCOMOCO_MOTIFS}"
  require_file "${HOCOMOCO_CLUSTERS}"
  ensure_genome_fasta
}

reconstruct_rna() {
  info "Reconstructing D0 RNA-seq differential expression with DESeq2"
  run_r analysis/rna_d0_deseq2.R "${RNA_RAW_TAR}" "${RNA_OUTDIR}" replicate_condition

  if [[ -s "Supplementary table 1 - D0 RNAseq REVIEWED.csv" ]]; then
    info "Generating reviewed-versus-reconstructed RNA comparison figures"
    run_r analysis/plot_reviewed_vs_reconstructed_de.R
  fi
}

build_promoter_layer() {
  info "Building target promoter intervals and promoter motif-occurrence panel"
  run_py analysis/build_generic_promoter_sets.py \
    --gtf "${GTF}" \
    --outdir "${PROMOTER_DIR}" \
    --upstream 1000 \
    --downstream 100 \
    --background protein_coding

  run_py analysis/extract_fasta_from_bed.py \
    --genome "${GENOME_FASTA}" \
    --bed "${PROMOTER_DIR}/target_promoters_1000up_100down_protein_coding.bed" \
    --out "${PROMOTER_DIR}/target_promoters_1000up_100down_protein_coding.fa"

  run_py analysis/target_promoter_tfbs_hits.py \
    --target-fasta "${PROMOTER_DIR}/target_promoters_1000up_100down_protein_coding.fa" \
    --motifs "${JASPAR_MOTIFS}" \
    --outdir "${PROMOTER_DIR}" \
    --relative-threshold 0.90

  run_r analysis/plot_target_tfbs_hits.R "${PROMOTER_DIR}" target_promoter_tfbs_occurrence_threshold090 0.90
}

reconstruct_atac() {
  info "Recovering ATAC replicates, calling MACS3 peaks, and counting consensus fragments"
  THREADS="${THREADS}" MACS="${MACS}" bash analysis/run_atac_reanalysis.sh

  info "Running edgeR differential accessibility for all samples"
  run_atac_edger edgeR ""

  info "Running edgeR differential accessibility for QC sensitivity model excluding WT3 and KO2"
  run_atac_edger edgeR_no_WT3_KO2 "WT3,KO2"

  info "Annotating target promoter accessibility"
  run_py analysis/annotate_atac_target_promoters.py
}

build_atac_motif_layers() {
  info "Building ATAC differential peak sets and JASPAR motif-enrichment summaries"
  run_py analysis/build_atac_tfbs_sets.py \
    --edgeR-dir "${ATAC_EDGE_QC}" \
    --outdir "${ATAC_TFBS_DIR}" \
    --fdr 0.05

  run_py analysis/extract_fasta_from_bed.py \
    --genome "${GENOME_FASTA}" \
    --bed "${ATAC_TFBS_DIR}/tested_background_peaks.bed" \
    --out "${ATAC_TFBS_DIR}/tested_background_peaks.fa"

  run_py analysis/atac_motif_enrichment.py \
    --fasta "${ATAC_TFBS_DIR}/tested_background_peaks.fa" \
    --membership "${ATAC_TFBS_DIR}/set_membership.tsv" \
    --motifs "${JASPAR_MOTIFS}" \
    --out "${ATAC_TFBS_DIR}/atac_motif_enrichment.tsv" \
    --relative-threshold 0.90

  run_r analysis/plot_atac_tfbs_enrichment.R \
    "${ATAC_TFBS_DIR}/atac_motif_enrichment.tsv" \
    "${ATAC_TFBS_DIR}" \
    atac_tfbs_enrichment \
    12

  run_r analysis/plot_atac_tfbs_family_heatmap.R \
    "${ATAC_TFBS_DIR}/atac_tfbs_enrichment_best_by_family.tsv" \
    "${ATAC_TFBS_DIR}" \
    atac_tfbs_family_heatmap

  info "Running HOCOMOCO matched-background motif enrichment"
  run_py analysis/deeper_motif_enrichment.py \
    --edgeR-dir "${ATAC_EDGE_QC}" \
    --tfbs-dir "${ATAC_TFBS_DIR}" \
    --gtf "${GTF}" \
    --rna-dir "${RNA_OUTDIR}" \
    --target-table "${RNA_OUTDIR}/rna_d0_target_genes_DESeq2_compact.tsv" \
    --motifs "${HOCOMOCO_MOTIFS}" \
    --outdir "${HOCOMOCO_ENRICH_DIR}" \
    --da-fdr 0.05 \
    --promoter-upstream 1000 \
    --promoter-downstream 100 \
    --tss-window 20000 \
    --relative-threshold 0.90

  run_py analysis/collapse_hocomoco_motif_clusters.py \
    --enrichment "${HOCOMOCO_ENRICH_DIR}/matched_motif_enrichment.tsv" \
    --clusters "${HOCOMOCO_CLUSTERS}" \
    --outdir "${HOCOMOCO_ENRICH_DIR}"

  run_r analysis/plot_deeper_motif_enrichment.R "${HOCOMOCO_ENRICH_DIR}"

  info "Building genome-wide ATAC motif validation panel"
  run_py analysis/plot_genomewide_atac_validation.py \
    --input "${HOCOMOCO_ENRICH_DIR}/matched_motif_enrichment_collapsed_best_by_family.tsv" \
    --outdir results/genomewide_atac_validation
}

build_target_neighborhood_layer() {
  info "Linking consensus ATAC peaks to promoter and TSS-centered +/-20 kb target regions"
  run_py analysis/target_regulatory_neighborhood_20kb.py \
    --edgeR-dir "${ATAC_EDGE_QC}" \
    --tfbs-dir "${ATAC_TFBS_DIR}" \
    --gtf "${GTF}" \
    --rna-dir "${RNA_OUTDIR}" \
    --target-table "${RNA_OUTDIR}/rna_d0_target_genes_DESeq2_compact.tsv" \
    --motifs "${JASPAR_MOTIFS}" \
    --promoter-summary "${PROMOTER_DIR}/target_promoter_tfbs_family_summary.tsv" \
    --outdir results/target_regulatory_neighborhood_20kb \
    --window 20000 \
    --promoter-upstream 1000 \
    --promoter-downstream 100 \
    --da-fdr 0.05 \
    --relative-threshold 0.90
}

build_all_hocomoco_target_sensitivity() {
  info "Running all-HOCOMOCO TSS-centered +/-20 kb target-neighborhood sensitivity scan"
  run_py analysis/all_hocomoco_target_neighborhood_sensitivity.py \
    --links results/target_regulatory_neighborhood_20kb/target_tss20kb_peak_links.tsv \
    --fasta "${ATAC_TFBS_DIR}/tested_background_peaks.fa" \
    --motifs "${HOCOMOCO_MOTIFS}" \
    --clusters "${HOCOMOCO_CLUSTERS}" \
    --outdir results/target_regulatory_neighborhood_20kb/all_hocomoco_sensitivity \
    --relative-threshold 0.90
}

merge_condition_bam() {
  local condition="$1"
  shift
  local out_bam="${FOOTPRINT_DIR}/pooled_bams/${condition}.clean.bam"
  local inputs=()
  local sample_id
  for sample_id in "$@"; do
    inputs+=("${ATAC_OUTDIR}/replicate_bams/${sample_id}.bam")
  done
  if [[ ! -s "${out_bam}" ]]; then
    samtools merge -@ "${CORES}" -f "${out_bam}" "${inputs[@]}"
  fi
  if [[ ! -s "${out_bam}.bai" ]]; then
    samtools index -@ "${CORES}" "${out_bam}"
  fi
}

run_filtered_footprinting() {
  if [[ "${RUN_FOOTPRINTING}" != "1" ]]; then
    info "Skipping TOBIAS rerun; checking for existing footprint summaries"
    require_file "${FOOTPRINT_DIR}/summary/candidate_hocomoco_bindetect_family_summary.tsv"
    require_file "${REGIONAL_FOOTPRINT_DIR}/regional_candidate_hocomoco_family_summary.tsv"
    return
  fi

  info "Running pooled TOBIAS footprinting with filtered HOCOMOCO candidate motifs"
  mkdir -p \
    "${FOOTPRINT_DIR}/pooled_bams" \
    "${FOOTPRINT_DIR}/atacorrect/WT" \
    "${FOOTPRINT_DIR}/atacorrect/KO" \
    "${FOOTPRINT_DIR}/atacorrect/NLS" \
    "${FOOTPRINT_DIR}/scorebigwig" \
    "${FOOTPRINT_DIR}/summary"

  if [[ ! -s "${HOCOMOCO_CANDIDATE_MOTIFS}" ]]; then
    run_py analysis/filter_meme_motifs.py \
      --motifs "${HOCOMOCO_MOTIFS}" \
      --out "${HOCOMOCO_CANDIDATE_MOTIFS}" \
      --manifest "${HOCOMOCO_CANDIDATE_MANIFEST}"
  fi

  merge_condition_bam WT WT1 WT2 WT4
  merge_condition_bam KO KO3 KO4
  merge_condition_bam NLS NLS1 NLS2

  local condition
  for condition in WT KO NLS; do
    local corrected_bw="${FOOTPRINT_DIR}/atacorrect/${condition}/${condition}_corrected.bw"
    local footprint_bw="${FOOTPRINT_DIR}/scorebigwig/${condition}_footprints.bw"
    if [[ ! -s "${corrected_bw}" ]]; then
      run_py analysis/run_tobias_fork.py ATACorrect \
        --bam "${FOOTPRINT_DIR}/pooled_bams/${condition}.clean.bam" \
        --genome "${GENOME_FASTA}" \
        --peaks "${ATAC_OUTDIR}/consensus_peaks.bed" \
        --outdir "${FOOTPRINT_DIR}/atacorrect/${condition}" \
        --prefix "${condition}" \
        --track-off uncorrected bias expected \
        --cores "${CORES}"
    fi

    if [[ ! -s "${footprint_bw}" ]]; then
      run_py analysis/run_tobias_fork.py ScoreBigwig \
        --signal "${corrected_bw}" \
        --regions "${ATAC_OUTDIR}/consensus_peaks.bed" \
        --output "${footprint_bw}" \
        --cores "${CORES}"
    fi
  done

  local bindetect_dir="${FOOTPRINT_DIR}/bindetect_candidate_hocomoco_compat"
  if [[ ! -s "${bindetect_dir}/candidate_hocomoco_results.txt" ]]; then
    run_py analysis/run_tobias_fork.py BINDetect \
      --signals \
        "${FOOTPRINT_DIR}/scorebigwig/WT_footprints.bw" \
        "${FOOTPRINT_DIR}/scorebigwig/KO_footprints.bw" \
        "${FOOTPRINT_DIR}/scorebigwig/NLS_footprints.bw" \
      --cond-names WT KO NLS \
      --motifs "${HOCOMOCO_CANDIDATE_MOTIFS}" \
      --genome "${GENOME_FASTA}" \
      --peaks "${ATAC_OUTDIR}/consensus_peaks.bed" \
      --outdir "${bindetect_dir}" \
      --prefix candidate_hocomoco \
      --skip-excel \
      --cores "${CORES}"
  fi

  run_py analysis/summarize_tobias_bindetect.py \
    --results "${bindetect_dir}/candidate_hocomoco_results.txt" \
    --manifest "${HOCOMOCO_CANDIDATE_MANIFEST}" \
    --outdir "${FOOTPRINT_DIR}/summary"

  run_py analysis/stratify_tobias_footprints_by_target_region.py \
    --bindetect-dir "${bindetect_dir}" \
    --manifest "${HOCOMOCO_CANDIDATE_MANIFEST}" \
    --promoter-links "${ATAC_OUTDIR}/target_promoter_peak_DA.tsv" \
    --tss20kb-links results/target_regulatory_neighborhood_20kb/target_tss20kb_peak_links.tsv \
    --outdir "${REGIONAL_FOOTPRINT_DIR}"
}

build_synthesis_and_final_figure() {
  info "Building regulatory evidence synthesis tables and final A4 PDF"
  run_py analysis/plot_regulatory_evidence_synthesis.py --promoter-only
  run_py analysis/build_cohesive_main_figure_set.py

  require_file "results/main_figure_set/main_figure_set_proximal_distal_combined.pdf"
  info "Done: results/main_figure_set/main_figure_set_proximal_distal_combined.pdf"
}

preflight
reconstruct_rna
build_promoter_layer
reconstruct_atac
build_atac_motif_layers
build_target_neighborhood_layer
build_all_hocomoco_target_sensitivity
run_filtered_footprinting
build_synthesis_and_final_figure
