# Target-gene +/-20 kb regulatory-neighborhood

This analysis links reconstructed consensus ATAC peaks to the 18 target genes when a peak overlaps a TSS-centered +/-20 kb interval. Peaks are annotated as promoter-proximal, gene-body, or distal-within-window links, then summarized for differential accessibility and TF-family motif occurrence.

Key counts:

- Peak-gene links: 100
- Unique linked ATAC peaks: 98
- Linked KO vs WT DA peaks: 24
- Linked NLS vs WT DA peaks: 32

## How to run

```bash
python analysis/target_regulatory_neighborhood_20kb.py
```

## Outputs

- `target_tss20kb_peak_links.tsv`
- `target_tss20kb_gene_summary.tsv`
- `target_tss20kb_family_summary.tsv`
- `target_tss20kb_family_by_gene.tsv`
- `target_tss20kb_promoter_comparison.tsv`
- `target_tss20kb_sensitivity.pdf`
