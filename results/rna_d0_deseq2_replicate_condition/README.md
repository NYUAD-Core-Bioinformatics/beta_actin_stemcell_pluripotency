# D0 RNA-seq DESeq2 Analysis With Replicate Blocking

This folder contains the same reconstructed D0 RNA-seq DESeq2 analysis as `results/rna_d0_deseq2`, but with a replicate-blocked design.

Command:

```bash
conda run -n rbio Rscript analysis/rna_d0_deseq2.R /private/tmp/GSE327304_RAW.tar results/rna_d0_deseq2_replicate_condition replicate_condition
```

Design:

```r
~ replicate + condition
```

## Outputs

- `rna_d0_raw_counts.tsv`: reconstructed raw count matrix.
- `rna_d0_metadata.csv`: sample metadata used by DESeq2.
- `rna_d0_deseq2_normalized_counts.tsv`: DESeq2 normalized counts.
- `rna_d0_DESeq2_KO_vs_WT.tsv`: KO versus WT contrast table.
- `rna_d0_DESeq2_NLS_vs_WT.tsv`: NLS versus WT contrast table.
- `rna_d0_DESeq2_NLS_vs_KO.tsv`: NLS versus KO contrast table.
- `rna_d0_target_genes_DESeq2_compact.tsv`: compact target-gene table.
