# Replicate-aware regional footprint-score tests

This analysis uses per-replicate TOBIAS `ScoreBigwig` tracks for the QC-clean sample set:
WT1, WT2, WT4, KO3, KO4, NLS1, and NLS2.

For each TF family and target-linked region, motif instances from the TOBIAS/BINDetect overview files were intersected with:

- target promoter-overlapping peaks;
- non-promoter TSS +/-20 kb linked peaks;
- distal-only TSS +/-20 kb linked peaks;
- all TSS +/-20 kb linked peaks.

For each replicate, the mean footprint score across motif instances was computed from that replicate's TOBIAS footprint-score bigWig. Welch two-sample tests were then run for KO vs WT, NLS vs WT, and NLS vs KO.

Outputs:

- `replicate_regional_family_sample_scores.tsv`
- `replicate_regional_family_tests.tsv`
- `replicate_regional_family_tests.pdf`

The test table contains family, region, contrast, condition means, condition sample sizes, Welch t-statistics, nominal P values, and Benjamini-Hochberg FDR values.
