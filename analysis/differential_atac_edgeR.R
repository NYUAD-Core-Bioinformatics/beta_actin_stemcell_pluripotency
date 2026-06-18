#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
})

outdir <- Sys.getenv("OUTDIR", "results/atac_reanalysis")
sample_file <- Sys.getenv("SAMPLES", "analysis/atac_reanalysis_samples.tsv")
counts_file <- file.path(outdir, "counts", "consensus_fragment_counts.tsv")
peaks_file <- file.path(outdir, "consensus_peaks.bed")
result_dir_name <- Sys.getenv("EDGE_R_RESULT_DIR", "edgeR")
exclude_samples <- strsplit(Sys.getenv("EXCLUDE_SAMPLES", ""), ",", fixed = TRUE)[[1]]
exclude_samples <- trimws(exclude_samples[nzchar(exclude_samples)])

edgeR_dir <- file.path(outdir, result_dir_name)
dir.create(edgeR_dir, showWarnings = FALSE, recursive = TRUE)

samples <- read.delim(sample_file, stringsAsFactors = FALSE, check.names = FALSE)
if (length(exclude_samples) > 0) {
  samples <- samples[!(samples$sample_id %in% exclude_samples), , drop = FALSE]
}
samples$condition <- factor(samples$condition, levels = c("WT", "KO", "NLS"))
counts_raw <- read.delim(counts_file, stringsAsFactors = FALSE, check.names = FALSE)
peaks <- read.delim(peaks_file, header = FALSE, stringsAsFactors = FALSE)
colnames(peaks) <- c("chrom", "start", "end", "peak_id")

stopifnot(all(samples$sample_id %in% colnames(counts_raw)))
counts <- as.matrix(counts_raw[, samples$sample_id, drop = FALSE])
rownames(counts) <- counts_raw$peak_id
storage.mode(counts) <- "integer"

y_all <- DGEList(counts = counts, samples = samples)
y_all <- calcNormFactors(y_all, method = "TMM")

keep <- filterByExpr(y_all, group = samples$condition, min.count = 10)
y <- y_all[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

design <- model.matrix(~ 0 + condition, data = y$samples)
colnames(design) <- sub("^condition", "", colnames(design))
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)

contrasts <- makeContrasts(
  KO_vs_WT = KO - WT,
  NLS_vs_WT = NLS - WT,
  NLS_vs_KO = NLS - KO,
  levels = design
)

write.delim <- function(x, file) {
  write.table(x, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}

lib <- data.frame(
  sample_id = y_all$samples$sample_id,
  condition = y_all$samples$condition,
  replicate = y_all$samples$replicate,
  lib.size = y_all$samples$lib.size,
  norm.factors = y_all$samples$norm.factors
)
write.delim(lib, file.path(edgeR_dir, "library_sizes.tsv"))

excluded <- data.frame(excluded_sample_id = exclude_samples)
write.delim(excluded, file.path(edgeR_dir, "excluded_samples.tsv"))

filter_summary <- data.frame(
  total_consensus_peaks = nrow(y_all),
  retained_peaks = nrow(y),
  filtered_peaks = nrow(y_all) - nrow(y)
)
write.delim(filter_summary, file.path(edgeR_dir, "filter_summary.tsv"))

for (contrast_name in colnames(contrasts)) {
  qlf <- glmQLFTest(fit, contrast = contrasts[, contrast_name])
  tab <- topTags(qlf, n = Inf, sort.by = "PValue")$table
  tab$peak_id <- rownames(tab)
  tab <- merge(tab, peaks, by = "peak_id", all.x = TRUE, sort = FALSE)
  tab <- tab[, c("peak_id", "chrom", "start", "end", setdiff(colnames(tab), c("peak_id", "chrom", "start", "end")))]
  write.delim(tab, file.path(edgeR_dir, paste0(contrast_name, "_edgeR.tsv")))
}

mds_png <- file.path(edgeR_dir, "atac_mds.png")
png(mds_png, width = 1800, height = 1500, res = 180)
plotMDS(y, labels = y$samples$sample_id, col = as.integer(y$samples$condition), main = "ATAC consensus peak counts")
legend("topright", legend = levels(y$samples$condition), col = seq_along(levels(y$samples$condition)), pch = 16, bty = "n")
dev.off()

summary_rows <- lapply(colnames(contrasts), function(contrast_name) {
  tab <- read.delim(file.path(edgeR_dir, paste0(contrast_name, "_edgeR.tsv")), stringsAsFactors = FALSE)
  data.frame(
    contrast = contrast_name,
    n_tested = nrow(tab),
    fdr_0_05 = sum(tab$FDR < 0.05, na.rm = TRUE),
    fdr_0_05_up = sum(tab$FDR < 0.05 & tab$logFC > 0, na.rm = TRUE),
    fdr_0_05_down = sum(tab$FDR < 0.05 & tab$logFC < 0, na.rm = TRUE),
    fdr_0_10 = sum(tab$FDR < 0.10, na.rm = TRUE)
  )
})
summary <- do.call(rbind, summary_rows)
write.delim(summary, file.path(edgeR_dir, "differential_accessibility_summary.tsv"))

message("Done: ", edgeR_dir)
