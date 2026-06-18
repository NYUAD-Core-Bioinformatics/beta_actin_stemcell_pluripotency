# External data

This directory documents data required to rerun the full analysis but not stored in GitHub.

## Required for full rerun

| Data class | Expected local path | External source | Why external |
|---|---|---|---|
| RNA D0 GEO raw-count archive | `data_external/GSE327304_RAW.tar` | GEO | Raw archive, reproducible from public source |
| ATAC merged BAMs | `BAM/WT_1234_merged.bam`, `BAM/KO_234_merged.bam`, `BAM/NLS_12_merged.bam` | Google Drive or GEO/SRA | Large sequencing alignments |
| Mouse genome FASTA | `resources/Mus_musculus.GRCm38.dna.toplevel.fa` | Ensembl release matching BAM header | Multi-GB reference file |
| Optional TOBIAS heavy outputs | `results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/` heavy subfolders | Google Drive or regenerated locally | Large BAM, bigWig, corrected signal, and per-motif folders |

## Included instead

The GitHub release includes compact processed outputs:

- RNA DESeq2 result tables and comparison figures.
- ATAC consensus peak BED and consensus fragment count matrix.
- edgeR differential accessibility tables from the QC-clean model.
- Motif enrichment tables/figures.
- Top-level TOBIAS/BINDetect result files and family/motif summaries.
- Composite figure panels.

## External hosting placeholders

Add stable links here before sharing publicly:

- RNA GEO accession or download link:
- ATAC raw/merged BAM hosting link:
- Reference genome download link:
- Optional full TOBIAS intermediate archive:
