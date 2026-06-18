# ATAC TFBS Motif Enrichment

This revisits the TFBS analysis using reconstructed differential ATAC peaks rather than generic promoters.

## Inputs

- Differential ATAC model: `results/atac_reanalysis/edgeR_no_WT3_KO2`
- Peak universe: all edgeR-tested consensus peaks from the QC-clean model
- Genome FASTA: Ensembl GRCm38 release 82, matching the BAM headers
- Motifs: JASPAR 2024 vertebrate non-redundant PFMs
- Motif scan threshold: relative PWM score >= 0.90

## Peak Sets

Peak sets were built at FDR < 0.05:

| Peak set | Peaks |
|---|---:|
| KO vs WT gained | 14,037 |
| KO vs WT lost | 17,626 |
| NLS vs WT gained | 14,799 |
| NLS vs WT lost | 22,471 |
| NLS vs KO gained/lost | 0 |

Because NLS vs KO has no FDR-significant DA peaks in the reconstructed ATAC model, there is no NLS-vs-KO motif enrichment result here.

## Outputs

- `tested_background_peaks.bed`: all tested ATAC peaks used as the motif background
- `tested_background_peaks.fa`: extracted GRCm38 sequences for the tested peak universe
- `sets/`: BED files for each DA peak set
- `set_summary.tsv`: DA peak-set sizes
- `set_membership.tsv`: peak-to-set membership table
- `atac_motif_enrichment.tsv`: motif-level enrichment results
- `atac_tfbs_enrichment_dotplot.png/pdf`: detailed motif dotplot
- `atac_tfbs_enrichment_best_by_family.tsv`: best motif per family and peak set
- `atac_tfbs_family_heatmap.png/pdf`: compact family-level summary

## How to run

```bash
python analysis/build_atac_tfbs_sets.py \
  --edgeR-dir results/atac_reanalysis/edgeR_no_WT3_KO2 \
  --outdir results/atac_tfbs/edgeR_no_WT3_KO2

python analysis/extract_fasta_from_bed.py \
  --genome resources/Mus_musculus.GRCm38.dna.toplevel.fa \
  --bed results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.bed \
  --out results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.fa

python analysis/atac_motif_enrichment.py \
  --fasta results/atac_tfbs/edgeR_no_WT3_KO2/tested_background_peaks.fa \
  --membership results/atac_tfbs/edgeR_no_WT3_KO2/set_membership.tsv \
  --out results/atac_tfbs/edgeR_no_WT3_KO2/atac_motif_enrichment.tsv

Rscript analysis/plot_atac_tfbs_enrichment.R
Rscript analysis/plot_atac_tfbs_family_heatmap.R
```

## Table notes

`atac_motif_enrichment.tsv` reports motif presence/absence enrichment for each DA peak set against all tested consensus peaks. Very small P values may be represented as `0` after floating-point underflow.
