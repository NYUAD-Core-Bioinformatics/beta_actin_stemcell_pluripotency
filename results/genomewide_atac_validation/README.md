# Genome-wide ATAC motif enrichment

This figure summarizes HOCOMOCO matched-background motif enrichment in genome-wide
differential ATAC peak sets for KO vs WT and NLS vs WT.

Rows are TF families. Each contrast is split into gain/open and loss/closed
differential ATAC peak sets. Cells show the best HOCOMOCO representative motif
per family and peak set when enrichment is positive and passes FDR < 0.05.

Input table:
`results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/matched_motif_enrichment_collapsed_best_by_family.tsv`

Outputs:

- `genomewide_atac_validation_KO_vs_WT_NLS_vs_WT.pdf`
- `genomewide_atac_validation_by_family.tsv`
