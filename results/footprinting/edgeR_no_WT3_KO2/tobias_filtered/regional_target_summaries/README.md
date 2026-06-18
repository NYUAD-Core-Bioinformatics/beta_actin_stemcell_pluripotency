# Regional target-linked TOBIAS motif-instance summaries

This folder stratifies existing TOBIAS/BINDetect motif-instance overview files by target-linked ATAC peak class.

Regions:

- `promoter`: consensus peaks overlapping the 18 target-gene promoter windows.
- `tss20kb_nonpromoter`: target-linked TSS +/-20 kb peaks excluding promoter-overlapping peaks; this includes intragenic/gene-body and local distal peaks.
- `tss20kb_distal_only`: target-linked TSS +/-20 kb peaks outside both promoter and gene body annotations.
- `tss20kb_all`: all target-linked TSS +/-20 kb peaks.

Output tables:

- `regional_candidate_hocomoco_motif_summary.tsv`
- `regional_candidate_hocomoco_family_summary.tsv`
- `regional_candidate_hocomoco_family_by_gene.tsv`

The reported footprint direction is the median motif-level site log2 footprint-score ratio from TOBIAS overview files, summarized within each region.
