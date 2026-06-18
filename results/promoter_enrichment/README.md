# Generic Promoter Motif Enrichment

This is the first-pass promoter-level TFBS enrichment setup for the 18 genes in `info.md`.

Current status:

- GENCODE M25 mouse annotation downloaded: `resources/gencode.vM25.annotation.gtf.gz`
- JASPAR 2024 vertebrate motifs downloaded: `resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt`
- Generic promoter BEDs built with `TSS -1000 bp / +100 bp`
- Target set: 18/18 genes mapped
- Background set: 21,815 protein-coding promoters, excluding the target genes

Generated files:

- `target_promoters_1000up_100down_protein_coding.bed`
- `background_promoters_1000up_100down_protein_coding.bed`
- `universe_promoters_1000up_100down_protein_coding.bed`
- `target_promoters_1000up_100down_protein_coding.tsv`
- `background_promoters_1000up_100down_protein_coding.tsv`
- `promoter_set_summary_1000up_100down_protein_coding.txt`

## Commands Run

```bash
python3 analysis/build_generic_promoter_sets.py \
  --gtf resources/gencode.vM25.annotation.gtf.gz \
  --outdir results/promoter_enrichment \
  --upstream 1000 \
  --downstream 100 \
  --background protein_coding
```

## Optional background enrichment command

The actual motif enrichment needs promoter FASTA sequences. The public mm10 FASTA is about 829 MB compressed, so it was not downloaded automatically.

Once an mm10/GRCm38 FASTA is available:

```bash
bash analysis/extract_promoter_fastas.sh resources/mm10.fa results/promoter_enrichment

python3 analysis/promoter_motif_enrichment.py \
  --target-fasta results/promoter_enrichment/target_promoters_1000up_100down_protein_coding.fa \
  --background-fasta results/promoter_enrichment/background_promoters_1000up_100down_protein_coding.fa \
  --motifs resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt \
  --out results/promoter_enrichment/generic_promoter_motif_enrichment_apriori.tsv
```

The motif script defaults to an a priori mechanosensing/pluripotency motif subset:

```text
STAT, KLF/SP, TEAD, SRF, SMAD, CDX, HAND, PAX, TBX, YAP, MEF2, RUNX, FOS/JUN
```

To scan all JASPAR vertebrate motifs:

```bash
python3 analysis/promoter_motif_enrichment.py \
  --target-fasta results/promoter_enrichment/target_promoters_1000up_100down_protein_coding.fa \
  --background-fasta results/promoter_enrichment/background_promoters_1000up_100down_protein_coding.fa \
  --motifs resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt \
  --motif-regex '.' \
  --out results/promoter_enrichment/generic_promoter_motif_enrichment_all_jaspar.tsv
```

## Target-Only TFBS Occurrence Figure

This target-only TFBS occurrence summary was generated for the 18 target promoters.

Inputs:

- Target promoters: `target_promoters_1000up_100down_protein_coding.fa`
- Motifs: `resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt`
- A priori motif families: `STAT`, `KLF/SP`, `TEAD/YAP`, `SRF`, `SMAD`, `CDX`, `HAND`, `PAX`, `T-box`, `MEF2`, `RUNX`, `AP-1`
- Relative PWM threshold: `0.90`

Commands:

```bash
python3 analysis/fetch_ucsc_sequences_for_bed.py \
  --bed results/promoter_enrichment/target_promoters_1000up_100down_protein_coding.bed \
  --out results/promoter_enrichment/target_promoters_1000up_100down_protein_coding.fa \
  --genome mm10 \
  --threads 8

python3 analysis/target_promoter_tfbs_hits.py \
  --target-fasta results/promoter_enrichment/target_promoters_1000up_100down_protein_coding.fa \
  --motifs resources/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt \
  --outdir results/promoter_enrichment \
  --relative-threshold 0.90

conda run -n rbio Rscript analysis/plot_target_tfbs_hits.R \
  results/promoter_enrichment \
  target_promoter_tfbs_occurrence_threshold090 \
  0.90
```

Outputs:

- `target_promoter_tfbs_occurrence_threshold090.png`
- `target_promoter_tfbs_occurrence_threshold090.pdf`
- `target_promoter_tfbs_family_summary.tsv`
- `target_promoter_tfbs_motif_summary.tsv`
- `target_promoter_tfbs_family_by_gene.tsv`
- `target_promoter_tfbs_hits_long.tsv`

In the occurrence figure, cell fill and printed cell labels both report family-level motif-hit counts; blank cells have zero hits.

Target-gene counts at threshold `0.90`:

- `KLF/SP`, `STAT`, and `HAND` family motifs occur in all 18 target promoters.
- `RUNX` and `SMAD` occur in 17/18.
- `T-box` and `TEAD/YAP` occur in 15/18.
- `PAX` occurs in 14/18.
- `AP-1` occurs in 13/18.
- `MEF2` occurs in 12/18.
- `CDX` occurs in 8/18.
- `SRF` has no hits at this stricter threshold.

Table columns:

- `target_promoter_tfbs_family_summary.tsv`: family-level target-gene hit counts.
- `target_promoter_tfbs_motif_summary.tsv`: motif-level target-gene hit counts.
- `target_promoter_tfbs_family_by_gene.tsv`: family-by-gene hit matrix.
- `target_promoter_tfbs_hits_long.tsv`: motif-by-gene maximum relative PWM scores and hit flags.
