# Deeper Motif Enrichment

This analysis extends the first ATAC TFBS scan by adding matched backgrounds,
an 18-gene-linked regulatory peak layer, family-level motif summaries, and RNA
overlap tables for TF genes.

## Inputs

- Differential ATAC model: `results/atac_reanalysis/edgeR_no_WT3_KO2`
- Tested peak FASTA: `results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.fa`
- Motifs: `resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt`
- Genome annotation: `resources/gencode.vM25.annotation.gtf.gz`
- RNA DESeq2: `results/rna_d0_deseq2_replicate_condition`
- Target genes: `results/rna_d0_deseq2_replicate_condition/rna_d0_target_genes_DESeq2_compact.tsv`
- Supplied quadrant gene tables: `SuppTable_Integration_KO_vs_WT.tsv`, `SuppTable_Integration_NLS_vs_WT.tsv`

## Commands

```bash
.venv/bin/python analysis/deeper_motif_enrichment.py
conda run -n rbio Rscript analysis/plot_deeper_motif_enrichment.R
```

## Outputs

- `matched_motif_enrichment.tsv`: motif-level enrichment with matched background
- `matched_motif_enrichment_best_by_family.tsv`: best motif per family and set
- `matched_family_enrichment.tsv`: family-collapsed enrichment
- `matched_set_summary.tsv`: tested set sizes and matched background sizes
- `target_linked_da_peaks.tsv`: reconstructed target-linked DA peaks
- `tf_candidate_rna_support.tsv`: motif candidates intersected with TF RNA DE tables
- `figure_1_global_matched_family_enrichment.png/pdf`
- `figure_2_target_linked_family_enrichment.png/pdf`
- `figure_3_tf_candidate_rna_support.png/pdf`

## Matched-background procedure

The first ATAC TFBS scan tested DA peaks against all tested peaks. This run uses
matched backgrounds binned by peak length, GC fraction, accessibility/logCPM,
and distance to nearest TSS.

For the 18-gene analysis, the supplied quadrant TSVs do not contain genomic
coordinates, so exact quadrant peak sequences cannot be recovered from those
files. Instead, this analysis links reconstructed consensus peaks to the 18
genes using promoter overlap, gene-body overlap, or TSS-proximal overlap within
20 kb, then tests linked DA peaks against same-direction DA backgrounds.

## Set Sizes

Global DA sets:

| Set | DA peaks | Matched background |
|---|---:|---:|
| KO vs WT gained | 14,037 | 9,084 |
| KO vs WT lost | 17,626 | 8,411 |
| NLS vs WT gained | 14,799 | 9,126 |
| NLS vs WT lost | 22,471 | 9,003 |

18-gene-linked DA sets:

| Set | Linked DA peaks | Matched same-direction DA background |
|---|---:|---:|
| KO vs WT gained | 13 | 244 |
| KO vs WT lost | 17 | 288 |
| NLS vs WT gained | 27 | 471 |
| NLS vs WT lost | 18 | 300 |

## Related output folders

- HOCOMOCO matched-background rerun: `results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2`
- Footprinting summaries: `results/footprinting/edgeR_no_WT3_KO2`
