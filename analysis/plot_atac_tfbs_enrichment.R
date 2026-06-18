suppressPackageStartupMessages({
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args) >= 1) args[[1]] else "results/atac_tfbs/edgeR_no_WT3_KO2/atac_motif_enrichment.tsv"
outdir <- if (length(args) >= 2) args[[2]] else dirname(infile)
prefix <- if (length(args) >= 3) args[[3]] else "atac_tfbs_enrichment"
top_n <- if (length(args) >= 4) as.integer(args[[4]]) else 12

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
x <- read.delim(infile, stringsAsFactors = FALSE, check.names = FALSE)
x$neg_log10_fdr <- -log10(pmax(x$fdr_bh_within_set, .Machine$double.xmin))
x$motif_label <- ifelse(is.na(x$motif_name) | x$motif_name == "", x$motif_id, x$motif_name)

selected <- do.call(rbind, lapply(split(x, x$set_name), function(z) {
  z <- z[order(z$fdr_bh_within_set, z$pvalue_enrichment, -z$log2_odds_ratio_haldane), ]
  head(z, min(top_n, nrow(z)))
}))
selected$set_name <- factor(selected$set_name, levels = unique(selected$set_name))
selected$motif_plot <- paste(selected$motif_label, selected$set_name, sep = " | ")
selected$motif_plot <- factor(selected$motif_plot, levels = rev(unique(selected$motif_plot)))

p <- ggplot(selected, aes(log2_odds_ratio_haldane, motif_plot)) +
  geom_vline(xintercept = 0, color = "grey55", linewidth = 0.3) +
  geom_point(aes(size = target_hit_fraction, color = family, alpha = neg_log10_fdr)) +
  scale_size_continuous(labels = scales::percent_format(accuracy = 1), range = c(2.2, 7)) +
  scale_alpha_continuous(range = c(0.55, 1), guide = "none") +
  facet_grid(set_name ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "TFBS motif enrichment in differential ATAC peaks",
    subtitle = "JASPAR 2024 a priori motif families; background = all edgeR-tested consensus peaks",
    x = "log2 odds ratio vs tested ATAC peak background",
    y = NULL,
    size = "Target hit fraction",
    color = "Motif family"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text.y = element_text(angle = 0, face = "bold"),
    plot.title = element_text(face = "bold")
  )

height <- max(7, 0.18 * nrow(selected) + 2)
ggsave(file.path(outdir, paste0(prefix, "_dotplot.png")), p, width = 11, height = height, dpi = 320)
ggsave(file.path(outdir, paste0(prefix, "_dotplot.pdf")), p, width = 11, height = height)

best_by_family <- do.call(rbind, lapply(split(x, paste(x$set_name, x$family, sep = "\t")), function(z) {
  z[order(z$fdr_bh_within_set, z$pvalue_enrichment, -z$log2_odds_ratio_haldane), ][1, ]
}))
best_by_family <- best_by_family[order(best_by_family$set_name, best_by_family$fdr_bh_within_set), ]
write.table(best_by_family, file.path(outdir, paste0(prefix, "_best_by_family.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

message("Wrote ATAC TFBS figure outputs to ", normalizePath(outdir))
