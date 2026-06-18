# Methods for the Proximal-Distal Regulatory Evidence Figure

## Data sources and genome annotation

RNA-seq and ATAC-seq analyses were performed for day 0 WT, KO, and NLS samples. RNA-seq differential expression was reconstructed from the GEO D0 raw count archive. ATAC-seq was reconstructed from BAM files for WT, KO, and NLS conditions. Genome coordinates used the Ensembl GRCm38 mouse assembly with Ensembl-style chromosome names. Gene annotations were taken from GENCODE mouse release M25. Unless stated otherwise, analyses were restricted to canonical autosomes and sex chromosomes.

The target set consisted of 18 genes grouped into extracellular matrix/niche, pluripotency/lineage transcription factor, and mechanosensing/adhesion categories. Promoter-proximal intervals were defined in a strand-aware manner as 1 kb upstream and 100 bp downstream of the annotated transcription start site (TSS). Expanded target neighborhoods were defined as TSS-centered +/-20 kb intervals. Peaks overlapping the promoter were classified as promoter-proximal; peaks within the +/-20 kb interval but outside the promoter interval were classified as non-promoter regional peaks.

## RNA-seq differential expression

D0 RNA-seq raw count files were assembled into a gene-by-sample count matrix for WT, KO, and NLS samples. Differential expression was performed with DESeq2 using a replicate-adjusted design of the form `~ replicate + condition`. Contrasts were computed for KO versus WT, NLS versus WT, and NLS versus KO. Result tables included base mean expression, log2 fold change, standard error, Wald test statistic, nominal P value, and Benjamini-Hochberg adjusted P value. These RNA-seq results were used to reconstruct the target-gene expression context and generate motif-candidate overlap tables, while the composite figure itself summarizes promoter motif occurrence, ATAC-linked footprint direction, regional motif coverage, and genome-wide ATAC motif enrichment.

## ATAC-seq reconstruction and differential accessibility

Replicate-level BAMs were filtered to retain properly paired alignments, primary alignments, pass-QC reads, non-duplicate reads, and MAPQ >= 30. Per-replicate peaks were called with MACS3 using paired-end BAM mode (`callpeak -f BAMPE`), a mouse genome size parameter, a q-value threshold of 0.01, and duplicate handling set to retain all reads after the upstream filtering step. Peaks from all recovered replicates were merged into a consensus peak set.

Fragments overlapping each consensus peak were counted for each replicate. Differential accessibility was tested with edgeR using TMM normalization, `filterByExpr` peak filtering with a minimum count of 10, a no-intercept condition design, robust dispersion estimation, and quasi-likelihood F tests. QC excluded WT3 and KO2. Differential ATAC peak sets were defined at FDR < 0.05. For KO versus WT and NLS versus WT, positive edgeR log fold change denotes gain/open accessibility in the perturbation relative to WT, and negative log fold change denotes loss/closed accessibility.

## Panel 1: proximal promoter motif grammar

Promoter intervals for the 18 target genes were extracted from GENCODE M25 annotations using the strand-aware TSS -1 kb/+100 bp definition. Promoter sequences were extracted from the GRCm38/mm10 genome. JASPAR 2024 vertebrate position weight matrices (PWM) were scanned across each target promoter using a relative PWM score threshold of 0.90. Motifs were retained for the candidate transcription-factor families AP-1, KLF/SP, TEAD/YAP, STAT, T-box, PAX, MEF2, CDX, RUNX, SMAD, HAND, and SRF.

Panel 1 is a descriptive promoter motif-occurrence heatmap. Columns represent target genes and rows represent transcription-factor motif families. Cell values are counts of distinct motif models within a family for which at least one site in the promoter sequence exceeded the relative PWM threshold. Blank cells indicate zero motif models passing the threshold.

## Panel 2: proximal plus non-promoter regional evidence synthesis

Consensus ATAC peaks were linked to target genes when they overlapped either the target promoter interval or the target TSS-centered +/-20 kb interval. Promoter-linked peaks and non-promoter +/-20 kb linked peaks were then summarized separately. The non-promoter category includes linked peaks within the expanded TSS-centered window that do not overlap the promoter interval, including intragenic and local distal accessible elements.

Footprinting was performed with TOBIAS on QC-clean condition-level pooled BAMs. WT1, WT2, and WT4 were pooled for WT; KO3 and KO4 were pooled for KO; and NLS1 and NLS2 were pooled for NLS. TOBIAS `ATACorrect` was run using the GRCm38 genome and the consensus ATAC peak set. TOBIAS `ScoreBigwig` was then used to compute footprint scores, and `BINDetect` was run with a filtered HOCOMOCO v14 CORE motif set restricted to the candidate transcription-factor families.

TOBIAS motif-instance overview files were stratified by target-linked region class. For each motif and region class, motif-site log2 footprint-score ratios were summarized for WT/KO and WT/NLS. Family-level values shown in Panel 2 are medians across motif-level regional medians. Positive WT/KO or WT/NLS values indicate higher regional footprint score in WT than in the perturbation. Negative values indicate higher regional footprint score in KO or NLS than in WT. The unit is therefore a regional motif-site log2 footprint-score ratio, summarized at the transcription-factor family level.

The paired coverage bars in Panel 2 report the number of target genes, out of 18, with at least one HOCOMOCO motif instance for each family in promoter-linked ATAC peaks and in non-promoter +/-20 kb linked ATAC peaks. These counts summarize target-layer motif availability in accessible regions.

As a full motif-universe sensitivity analysis, all HOCOMOCO v14 CORE motifs were also scanned across the ATAC peaks linked to the 18 target genes within the +/-20 kb neighborhoods. Motif calls were collapsed by HOCOMOCO motif cluster, and clusters containing one of the candidate transcription-factor families were labeled after scanning. Output tables report motif-level hit counts, cluster-collapsed hit counts, target-gene coverage, and candidate-family labels.

## Panel 3: genome-wide ATAC motif validation

Genome-wide differential ATAC peaks from the edgeR sensitivity model were split into KO-versus-WT gain/open, KO-versus-WT loss/closed, NLS-versus-WT gain/open, and NLS-versus-WT loss/closed sets using FDR < 0.05 and the sign of the edgeR log fold change. HOCOMOCO v14 CORE motifs were scanned over all tested consensus peak sequences using a relative PWM threshold of 0.90. Motifs were filtered to the same candidate transcription-factor families used in the target-region analyses.

For each differential peak set, motif enrichment was tested against matched non-set background peaks selected from the tested peak universe. Background matching used sequence length, GC fraction, ATAC abundance, and distance to the nearest protein-coding TSS. Enrichment was evaluated on motif presence or absence using a one-sided hypergeometric/Fisher-equivalent test. Odds ratios were estimated with a Haldane correction and reported as log2 odds ratios. P values were adjusted within each differential peak set using the Benjamini-Hochberg method.

HOCOMOCO motif results were annotated with HOCOMOCO v14 motif-cluster metadata and collapsed by motif cluster to reduce redundancy among closely related motif models. For each transcription-factor family and differential peak set, the strongest cluster-collapsed representative motif was retained. Panel 3 reports positive log2 odds ratios only when enrichment passed FDR < 0.05. Cells labeled `ns` were not significantly positively enriched under this matched-background test. The column labels include the number of peaks in each differential accessibility set.
