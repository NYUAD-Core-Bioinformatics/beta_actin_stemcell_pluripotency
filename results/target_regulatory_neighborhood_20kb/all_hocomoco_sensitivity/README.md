# All-HOCOMOCO target-neighborhood sensitivity scan

This analysis scans the full HOCOMOCO v14 CORE motif collection across ATAC
peaks linked to the 18 target genes within TSS-centered +/-20 kb neighborhoods.

Parameters:

- motif universe: all HOCOMOCO motifs in `resources/H14CORE_meme_format.meme`
- relative PWM threshold: 0.9
- target region universe: promoter and non-promoter ATAC peaks linked to the 18 genes within +/-20 kb of the TSS
- redundancy handling: motif calls collapsed by HOCOMOCO cluster

Outputs:

- `all_hocomoco_tss20kb_motif_summary.tsv`: motif-level target-neighborhood hit summary.
- `all_hocomoco_tss20kb_cluster_summary.tsv`: cluster-collapsed full motif-universe summary.
- `all_hocomoco_tss20kb_cluster_sensitivity.pdf`: ranked cluster summary with candidate-family clusters highlighted.

Command:

```bash
python analysis/all_hocomoco_target_neighborhood_sensitivity.py
```
