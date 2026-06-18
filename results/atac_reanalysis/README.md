# ATAC Reanalysis

This is our reconstruction from the collaborator-provided merged BAMs in `BAM/`.

## Input Recovery

The merged BAMs preserved read-group tags, so replicate-level BAMs were recovered by splitting/filtering reads on `RG`.

- WT: `WT1`, `WT2`, `WT3`, `WT4`
- KO: `KO2`, `KO3`, `KO4`
- NLS: `NLS1`, `NLS2`

The BAM headers indicate alignment to Ensembl GRCm38 release 82:

`Mus_musculus.GRCm38.dna.toplevel.fa`

Contigs therefore use Ensembl-style names such as `1`, `2`, `X`, `Y`, not UCSC-style `chr1`.

## Workflow

Main command:

```bash
THREADS=4 bash analysis/run_atac_reanalysis.sh
```

The workflow:

1. Split merged BAMs by read group.
2. Filter to properly paired, pass-QC, primary alignments with MAPQ >= 30.
3. Call per-replicate peaks with MACS3 `callpeak -f BAMPE -g mm -q 0.01`.
4. Merge per-replicate narrowPeak calls into a canonical-chromosome consensus peak set.
5. Count one properly paired fragment per molecule over the consensus peaks.
6. Run edgeR quasi-likelihood differential accessibility.

MACS3 was used instead of MACS2 because it keeps the MACS-style interface while avoiding legacy Python packaging issues.

## Main Outputs

- `replicate_bams/`: recovered filtered replicate BAMs and indexes
- `macs3_peaks/`: per-replicate MACS3 peak calls
- `consensus_peaks.bed`: 162,388 merged consensus peaks
- `counts/consensus_fragment_counts.tsv`: fragment counts for 162,388 peaks x 9 samples
- `edgeR/`: primary all-sample edgeR results
- `edgeR_no_WT3_KO2/`: sensitivity edgeR results excluding QC outliers `WT3` and `KO2`
- `target_promoter_peak_DA.tsv`: reconstructed ATAC DA for peaks overlapping the 18 target promoters
- `target_promoter_gene_DA_summary.tsv`: gene-level target promoter summary

## Differential Accessibility Summary

Primary all-sample model:

| Contrast | Tested peaks | FDR < 0.05 | Up | Down |
|---|---:|---:|---:|---:|
| KO vs WT | 161,141 | 25,427 | 11,301 | 14,126 |
| NLS vs WT | 161,141 | 30,274 | 12,448 | 17,826 |
| NLS vs KO | 161,141 | 0 | 0 | 0 |

Sensitivity model excluding `WT3` and `KO2`:

| Contrast | Tested peaks | FDR < 0.05 | Up | Down |
|---|---:|---:|---:|---:|
| KO vs WT | 160,037 | 31,663 | 14,037 | 17,626 |
| NLS vs WT | 160,037 | 37,270 | 14,799 | 22,471 |
| NLS vs KO | 160,037 | 0 | 0 | 0 |

## QC metadata

- `edgeR/atac_mds.png`: all-sample MDS plot.
- `edgeR/library_sizes.tsv`: all-sample library sizes and normalization factors.
- `edgeR_no_WT3_KO2/excluded_samples.tsv`: samples excluded from the QC sensitivity model.
- `edgeR_no_WT3_KO2/library_sizes.tsv`: QC-clean model library sizes and normalization factors.
