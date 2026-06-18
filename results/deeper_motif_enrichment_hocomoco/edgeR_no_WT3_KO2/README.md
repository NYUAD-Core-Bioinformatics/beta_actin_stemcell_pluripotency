# HOCOMOCO Deeper Motif Enrichment

This reruns the deeper ATAC motif analysis with HOCOMOCO v14 CORE mouse motifs
and explicitly collapses redundant motif calls using the HOCOMOCO cluster list.
It uses the same analysis code as the JASPAR-based run in
`results/deeper_motif_enrichment/edgeR_no_WT3_KO2`.

## Inputs

- Differential ATAC model: `results/atac_reanalysis/edgeR_no_WT3_KO2`
- Tested peak FASTA: `results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.fa`
- HOCOMOCO motifs: `resources/H14CORE_meme_format.meme`
- HOCOMOCO clusters: `resources/H14CORE-CLUSTERED_cluster_list.tsv`
- Genome annotation: `resources/gencode.vM25.annotation.gtf.gz`
- RNA DESeq2: `results/rna_d0_deseq2_replicate_condition`

## Commands

```bash
.venv/bin/python analysis/deeper_motif_enrichment.py \
  --motifs resources/H14CORE_meme_format.meme \
  --outdir results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2

.venv/bin/python analysis/collapse_hocomoco_motif_clusters.py \
  --enrichment results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/matched_motif_enrichment.tsv \
  --outdir results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2

conda run -n rbio Rscript analysis/plot_deeper_motif_enrichment.R \
  results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2
```

## Outputs

- `matched_motif_enrichment.tsv`: HOCOMOCO motif-level enrichment
- `matched_family_enrichment.tsv`: family-collapsed enrichment
- `matched_motif_enrichment_hocomoco_cluster_annotated.tsv`: motif enrichment annotated with HOCOMOCO cluster metadata
- `matched_motif_enrichment_collapsed_by_hocomoco_cluster.tsv`: best motif per HOCOMOCO cluster and set
- `matched_motif_enrichment_collapsed_best_by_family.tsv`: best cluster-collapsed motif per family and set
- `figure_1_global_matched_family_enrichment.png/pdf`
- `figure_2_target_linked_family_enrichment.png/pdf`
- `figure_3_tf_candidate_rna_support.png/pdf`

## Table notes

The collapsed HOCOMOCO tables retain one motif per HOCOMOCO cluster for each
tested set, ranked by FDR, P value, and log2 odds ratio. The
`matched_motif_enrichment_collapsed_best_by_family.tsv` table then keeps the
best cluster-collapsed row for each candidate TF family and set.
