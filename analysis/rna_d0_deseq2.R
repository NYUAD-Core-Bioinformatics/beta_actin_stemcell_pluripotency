suppressPackageStartupMessages({
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
tarfile <- if (length(args) >= 1) args[[1]] else "/private/tmp/GSE327304_RAW.tar"
outdir <- if (length(args) >= 2) args[[2]] else "results/rna_d0_deseq2"
design_mode <- if (length(args) >= 3) args[[3]] else "condition"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(tarfile)) {
  stop("RNA GEO tar file not found: ", tarfile)
}

samples <- data.frame(
  sample_id = c(
    "GSM9653164", "GSM9653167", "GSM9653170", "GSM9653173",
    "GSM9653165", "GSM9653168", "GSM9653171", "GSM9653174",
    "GSM9653166", "GSM9653169", "GSM9653172", "GSM9653175"
  ),
  condition = factor(
    c(rep("WT", 4), rep("KO", 4), rep("NLS", 4)),
    levels = c("WT", "KO", "NLS")
  ),
  timepoint = "D0",
  replicate = rep(paste0("R", 1:4), 3),
  file = c(
    "GSM9653164_sd5406_L20240919-1_025_S21_rawCounts.txt.gz",
    "GSM9653167_sd5406_L20240919-1_028_S18_rawCounts.txt.gz",
    "GSM9653170_sd5406_L20240919-1_031_S15_rawCounts.txt.gz",
    "GSM9653173_sd5406_L20240919-1_034_S12_rawCounts.txt.gz",
    "GSM9653165_sd5406_L20240919-1_026_S20_rawCounts.txt.gz",
    "GSM9653168_sd5406_L20240919-1_029_S17_rawCounts.txt.gz",
    "GSM9653171_sd5406_L20240919-1_032_S14_rawCounts.txt.gz",
    "GSM9653174_sd5406_L20240919-1_035_S11_rawCounts.txt.gz",
    "GSM9653166_sd5406_L20240919-1_027_S19_rawCounts.txt.gz",
    "GSM9653169_sd5406_L20240919-1_030_S16_rawCounts.txt.gz",
    "GSM9653172_sd5406_L20240919-1_033_S13_rawCounts.txt.gz",
    "GSM9653175_sd5406_L20240919-1_036_S10_rawCounts.txt.gz"
  ),
  stringsAsFactors = FALSE
)

rownames(samples) <- samples$sample_id
samples$replicate <- factor(samples$replicate)
write.csv(samples, file.path(outdir, "rna_d0_metadata.csv"), row.names = FALSE)

tmpdir <- tempfile("gse327304_d0_deseq2_")
dir.create(tmpdir)
on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)

utils::untar(tarfile, files = samples$file, exdir = tmpdir)

read_counts <- function(path) {
  x <- read.delim(
    gzfile(path),
    header = FALSE,
    col.names = c("gene_id", "count"),
    stringsAsFactors = FALSE
  )
  x$count <- as.integer(x$count)
  x
}

count_tables <- lapply(file.path(tmpdir, samples$file), read_counts)
gene_id <- count_tables[[1]]$gene_id
if (!all(vapply(count_tables, function(x) identical(x$gene_id, gene_id), logical(1)))) {
  stop("Gene IDs are not identical across D0 count files.")
}

counts <- do.call(cbind, lapply(count_tables, `[[`, "count"))
rownames(counts) <- gene_id
colnames(counts) <- samples$sample_id

write.table(
  data.frame(gene_id = rownames(counts), counts, check.names = FALSE),
  file.path(outdir, "rna_d0_raw_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (design_mode == "condition") {
  design_formula <- ~ condition
} else if (design_mode %in% c("replicate_condition", "paired")) {
  design_formula <- ~ replicate + condition
} else {
  stop("Unknown design mode: ", design_mode, ". Use 'condition' or 'replicate_condition'.")
}

writeLines(deparse(design_formula), file.path(outdir, "design_formula.txt"))

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = samples,
  design = design_formula
)

# Keep genes with enough counts for meaningful dispersion estimation.
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep, ]
dds <- DESeq(dds)

saveRDS(dds, file.path(outdir, "rna_d0_deseq2_dds.rds"))

write.table(
  data.frame(gene_id = rownames(dds), counts(dds, normalized = TRUE), check.names = FALSE),
  file.path(outdir, "rna_d0_deseq2_normalized_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

contrast_results <- function(name, contrast) {
  res <- results(dds, contrast = contrast, alpha = 0.05)
  tab <- as.data.frame(res)
  tab$gene_id <- rownames(tab)
  tab <- tab[, c("gene_id", setdiff(colnames(tab), "gene_id"))]
  tab <- tab[order(tab$pvalue), ]
  outfile <- file.path(outdir, paste0("rna_d0_DESeq2_", name, ".tsv"))
  write.table(tab, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
  tab
}

res_ko_wt <- contrast_results("KO_vs_WT", c("condition", "KO", "WT"))
res_nls_wt <- contrast_results("NLS_vs_WT", c("condition", "NLS", "WT"))
res_nls_ko <- contrast_results("NLS_vs_KO", c("condition", "NLS", "KO"))

target_groups <- list(
  "ECM_niche" = c("Col1a1", "Col1a2", "Hapln1", "Tnc", "Slit1", "Col4a6", "Col4a5"),
  "pluripotency_lineage_TF" = c("Stat3", "Klf5", "Hand1", "Pax6", "T", "Cdx2"),
  "mechanosensing_adhesion" = c("Itgav", "Vcl", "Piezo1", "Lmna", "Itga1")
)
targets <- unlist(target_groups, use.names = FALSE)
target_map <- data.frame(
  target_order = seq_along(targets),
  gene_group = rep(names(target_groups), lengths(target_groups)),
  gene_name = targets,
  stringsAsFactors = FALSE
)

atac_file <- "Supplementary table 2 - ATAC-seq_gene_table.csv"
if (file.exists(atac_file)) {
  atac <- read.csv(atac_file, stringsAsFactors = FALSE)
  atac$gene_id_stripped <- sub("\\..*$", "", atac$gene_id)
  target_map <- merge(
    target_map,
    unique(atac[, c("gene_name", "gene_id_stripped")]),
    by = "gene_name",
    all.x = TRUE,
    sort = FALSE
  )
  colnames(target_map)[colnames(target_map) == "gene_id_stripped"] <- "gene_id"
}

merge_contrast <- function(target_df, res, prefix) {
  wanted <- res[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  colnames(wanted)[-1] <- paste(prefix, colnames(wanted)[-1], sep = "_")
  merge(target_df, wanted, by = "gene_id", all.x = TRUE, sort = FALSE)
}

if ("gene_id" %in% colnames(target_map)) {
  target_summary <- merge_contrast(target_map, res_ko_wt, "KO_vs_WT")
  target_summary <- merge_contrast(target_summary, res_nls_wt, "NLS_vs_WT")
  target_summary <- merge_contrast(target_summary, res_nls_ko, "NLS_vs_KO")

  sample_ids_by_condition <- split(samples$sample_id, samples$condition)
  raw_means <- data.frame(
    gene_id = rownames(counts),
    WT_raw_mean = rowMeans(counts[, sample_ids_by_condition$WT, drop = FALSE]),
    KO_raw_mean = rowMeans(counts[, sample_ids_by_condition$KO, drop = FALSE]),
    NLS_raw_mean = rowMeans(counts[, sample_ids_by_condition$NLS, drop = FALSE]),
    check.names = FALSE
  )

  compact_summary <- merge(target_summary, raw_means, by = "gene_id", all.x = TRUE, sort = FALSE)
  compact_summary <- compact_summary[order(compact_summary$target_order), ]
  compact_summary$KO_vs_WT_sig_FDR_0_05 <- !is.na(compact_summary$KO_vs_WT_padj) & compact_summary$KO_vs_WT_padj < 0.05
  compact_summary$NLS_vs_WT_sig_FDR_0_05 <- !is.na(compact_summary$NLS_vs_WT_padj) & compact_summary$NLS_vs_WT_padj < 0.05
  compact_summary$NLS_vs_KO_sig_FDR_0_05 <- !is.na(compact_summary$NLS_vs_KO_padj) & compact_summary$NLS_vs_KO_padj < 0.05

  write.table(
    compact_summary,
    file.path(outdir, "rna_d0_target_genes_DESeq2_compact.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

summary_counts <- data.frame(
  contrast = c("KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO"),
  tested_genes = c(sum(!is.na(res_ko_wt$pvalue)), sum(!is.na(res_nls_wt$pvalue)), sum(!is.na(res_nls_ko$pvalue))),
  padj_0_05 = c(
    sum(!is.na(res_ko_wt$padj) & res_ko_wt$padj < 0.05),
    sum(!is.na(res_nls_wt$padj) & res_nls_wt$padj < 0.05),
    sum(!is.na(res_nls_ko$padj) & res_nls_ko$padj < 0.05)
  ),
  padj_0_10 = c(
    sum(!is.na(res_ko_wt$padj) & res_ko_wt$padj < 0.10),
    sum(!is.na(res_nls_wt$padj) & res_nls_wt$padj < 0.10),
    sum(!is.na(res_nls_ko$padj) & res_nls_ko$padj < 0.10)
  )
)

write.csv(summary_counts, file.path(outdir, "rna_d0_DESeq2_summary_counts.csv"), row.names = FALSE)

message("Wrote RNA D0 DESeq2 results to ", normalizePath(outdir), " using design ", deparse(design_formula))
