# Included and excluded files

## Included

The release includes compact processed outputs:

- `analysis/`: reproducible scripts.
- `resources/gencode.vM25.annotation.gtf.gz`: compact gene annotation.
- `resources/*motif*`, `resources/H14*`, `resources/JASPAR*`: motif resources used by the enrichment analyses.
- `results/rna_d0_deseq2_replicate_condition/`: RNA count matrix, metadata, DESeq2 tables, and target summaries, excluding R serialized objects.
- `results/rna_de_comparison_figures/`: figures comparing reconstructed RNA DE to the provided table.
- `results/atac_reanalysis/`: consensus peaks, consensus fragment counts, QC-clean edgeR tables, MDS plot, and target promoter DA summaries.
- `results/atac_tfbs/edgeR_no_WT3_KO2/`: ATAC TFBS enrichment tables and figures, excluding generated FASTA files.
- `results/deeper_motif_enrichment*/`: matched-background motif enrichment and collapsed motif-family summaries.
- `results/promoter_enrichment/`: promoter-proximal motif occurrence/enrichment summaries.
- `results/target_regulatory_neighborhood_20kb/`: TSS-centered 20 kb sensitivity analysis outputs.
- `results/footprinting/edgeR_no_WT3_KO2/`: footprinting readiness audit, top-level TOBIAS/BINDetect results, and summary figures.
- `results/regulatory_synthesis_network/`: regulatory summary panel and backing table.

## Excluded

The release excludes large raw or generated objects:

- Raw merged ATAC BAMs in `BAM/`.
- Recovered replicate BAMs and indexes in `results/atac_reanalysis/replicate_bams/`.
- Per-replicate MACS3 peak-call folders and logs.
- Multi-GB mouse genome FASTA files.
- Generated peak/promoter FASTA files.
- TOBIAS pooled BAMs, corrected cutsite bigWigs, footprint-score bigWigs, and per-motif BINDetect folders.
- R serialized objects such as DESeq2 `dds.rds`.

These files are hosted externally or regenerated locally.
