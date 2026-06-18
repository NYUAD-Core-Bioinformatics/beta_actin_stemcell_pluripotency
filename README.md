# PG regulatory analysis

This repository is a compact, GitHub-ready export of the RNA/ATAC regulatory analysis. It contains code, small reference resources, processed result tables, and figures. Raw sequencing data and heavyweight generated intermediates are intentionally externalized.

## Repository layout

- `analysis/`: scripts used for RNA DESeq2, ATAC reanalysis, motif enrichment, footprinting summaries, and target-neighborhood sensitivity.
- `resources/`: compact annotation and motif resources used by the analysis.
- `results/`: processed tables and generated figures.
- `data_external/`: instructions and placeholders for raw data hosted on GEO or Google Drive.
- `docs/`: rerun order and a manifest of included/excluded result classes.

## Included outputs

- RNA D0 DESeq2 reconstruction: `results/rna_d0_deseq2_replicate_condition/`
- RNA comparison figures: `results/rna_de_comparison_figures/`
- Reconstructed ATAC differential accessibility: `results/atac_reanalysis/`
- Global ATAC TFBS enrichment: `results/atac_tfbs/edgeR_no_WT3_KO2/`
- HOCOMOCO/JASPAR deeper motif enrichment: `results/deeper_motif_enrichment*/`
- Target promoter and 20 kb neighborhood analyses: `results/promoter_enrichment/` and `results/target_regulatory_neighborhood_20kb/`
- TOBIAS/BINDetect summary outputs: `results/footprinting/edgeR_no_WT3_KO2/`
- Regulatory summary figure: `results/regulatory_synthesis_network/`

## Data policy

The GitHub export excludes raw BAMs, recovered replicate BAMs, genome FASTA files, bigWig tracks, TOBIAS corrected signal files, and per-motif BINDetect folders. These files are externalized through GEO, institutional storage, or Google Drive.

Small processed matrices and result tables are included when they fit GitHub size expectations.

Motif database files in `resources/` are included only when redistribution is permitted under the relevant JASPAR/HOCOMOCO terms. Otherwise, `data_external/README.md` provides the external data location or download instructions.

## Quick start

```bash
conda env create -f environment.yml
conda activate pg-regulatory-analysis
```

The included results can be inspected without downloading raw data. To rerun the full pipeline, place the external files described in `data_external/README.md` at the expected paths, then follow `docs/REPRODUCIBILITY.md`.
