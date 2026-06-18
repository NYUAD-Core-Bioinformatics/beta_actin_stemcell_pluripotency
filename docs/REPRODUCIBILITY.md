# Reproducibility

This file describes the intended rerun order. The repository already contains processed outputs, so these steps are needed only when regenerating results from raw or external data.

## 1. Create environment

```bash
conda env create -f environment.yml
conda activate pg-regulatory-analysis
```

## 2. Place external files

See `data_external/README.md`. For a full rerun, the expected files are:

```text
data_external/GSE327304_RAW.tar
BAM/WT_1234_merged.bam
BAM/KO_234_merged.bam
BAM/NLS_12_merged.bam
resources/Mus_musculus.GRCm38.dna.toplevel.fa
```

## 3. RNA D0 reconstruction

```bash
Rscript analysis/rna_d0_deseq2.R data_external/GSE327304_RAW.tar results/rna_d0_deseq2_replicate_condition replicate_condition
Rscript analysis/plot_reviewed_vs_reconstructed_de.R
```

The DESeq2 script uses the D0 GEO raw-count files and a `~ replicate + condition` design.

## 4. ATAC reanalysis

```bash
THREADS=8 bash analysis/run_atac_reanalysis.sh
EXCLUDE_SAMPLES=WT3,KO2 EDGE_R_RESULT_DIR=edgeR_no_WT3_KO2 Rscript analysis/differential_atac_edgeR.R
```

This reconstructs replicate-level ATAC counts from preserved BAM read groups, calls per-replicate MACS3 peaks, builds a consensus peak set, counts fragments, and runs edgeR quasi-likelihood differential accessibility.

## 5. ATAC-aware motif enrichment

```bash
python analysis/build_atac_tfbs_sets.py --edgeR-dir results/atac_reanalysis/edgeR_no_WT3_KO2 --outdir results/atac_tfbs/edgeR_no_WT3_KO2
python analysis/extract_fasta_from_bed.py --genome resources/Mus_musculus.GRCm38.dna.toplevel.fa --bed results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.bed --out results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.fa
python analysis/atac_motif_enrichment.py --fasta results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.fa --membership results/atac_tfbs/edgeR_no_WT3_KO2/set_membership.tsv --out results/atac_tfbs/edgeR_no_WT3_KO2/atac_motif_enrichment.tsv
Rscript analysis/plot_atac_tfbs_enrichment.R
Rscript analysis/plot_atac_tfbs_family_heatmap.R
```

The release excludes generated FASTA files by default; they can be regenerated from the reference genome.

## 6. Deeper motif and target-neighborhood analyses

```bash
python analysis/deeper_motif_enrichment.py
Rscript analysis/plot_deeper_motif_enrichment.R
python analysis/target_regulatory_neighborhood_20kb.py
python analysis/plot_regulatory_evidence_synthesis.py
```

These steps generate matched-background HOCOMOCO/JASPAR motif tables, promoter/target-linked summaries, TSS-centered 20 kb outputs, and regulatory summary figures.

## 7. Footprinting summaries

The included footprinting summaries can be inspected without rerunning TOBIAS. To rerun the full footprinting workflow, restore the external BAM and genome FASTA files, then run:

```bash
bash results/footprinting/edgeR_no_WT3_KO2/run_tobias_filtered_footprinting.sh
python analysis/summarize_tobias_bindetect.py --results results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/bindetect_candidate_hocomoco_compat/candidate_hocomoco_results.txt --manifest resources/H14CORE_candidate_mechanism_motifs.tsv --outdir results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/summary
```

TOBIAS creates large pooled BAMs, corrected bigWigs, footprint-score bigWigs, and per-motif BINDetect folders. These are intentionally excluded from GitHub.

## 8. Regenerate summary figures

```bash
Rscript analysis/plot_comprehensive_summary_figures.R
```

Generated figures are written under `results/`.
