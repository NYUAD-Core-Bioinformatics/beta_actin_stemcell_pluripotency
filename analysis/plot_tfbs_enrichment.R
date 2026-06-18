suppressPackageStartupMessages({
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args) >= 1) args[[1]] else "results/promoter_enrichment/generic_promoter_motif_enrichment_apriori.tsv"
outdir <- if (length(args) >= 2) args[[2]] else "results/promoter_enrichment"
prefix <- if (length(args) >= 3) args[[3]] else "generic_promoter_tfbs_enrichment"
top_n <- if (length(args) >= 4) as.integer(args[[4]]) else 30

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

family_from_name <- function(x) {
  y <- toupper(x)
  ifelse(grepl("KLF|SP[0-9]", y), "KLF/SP",
  ifelse(grepl("PAX", y), "PAX",
  ifelse(grepl("TEAD|YAP", y), "TEAD/YAP",
  ifelse(grepl("SMAD", y), "SMAD",
  ifelse(grepl("SRF", y), "SRF",
  ifelse(grepl("TBX|TBXT|BRACHYURY", y), "T-box",
  ifelse(grepl("CDX", y), "CDX",
  ifelse(grepl("HAND", y), "HAND",
  ifelse(grepl("FOS|JUN|AP-1", y), "AP-1",
  ifelse(grepl("RUNX", y), "RUNX",
  ifelse(grepl("MEF2", y), "MEF2",
  ifelse(grepl("STAT", y), "STAT", "Other"))))))))))))
}

x <- read.delim(infile, sep = "\t", stringsAsFactors = FALSE)
if (nrow(x) == 0) {
  stop("No motif enrichment rows found in ", infile)
}

x$motif_label <- ifelse(x$motif_name == "" | is.na(x$motif_name), x$motif_id, x$motif_name)
x$family <- family_from_name(x$motif_label)
x$neg_log10_p <- -log10(pmax(x$pvalue_enrichment, .Machine$double.xmin))
x$neg_log10_fdr <- -log10(pmax(x$fdr_bh, .Machine$double.xmin))
x$hit_label <- paste0(x$target_hits, "/", x$target_total, " target promoters")

plot_df <- x[order(x$pvalue_enrichment, -x$log2_odds_ratio_haldane), ]
plot_df <- head(plot_df, min(top_n, nrow(plot_df)))
plot_df$motif_label <- factor(plot_df$motif_label, levels = rev(plot_df$motif_label))

sig_count <- sum(x$fdr_bh < 0.05, na.rm = TRUE)
subtitle <- paste0(
  "Generic promoters: TSS -1000/+100 bp; background = protein-coding promoters. ",
  "FDR < 0.05 motifs: ", sig_count, "."
)

dotplot <- ggplot(plot_df, aes(log2_odds_ratio_haldane, motif_label)) +
  geom_vline(xintercept = 0, color = "grey55", linewidth = 0.3) +
  geom_point(aes(size = target_hits, color = family, alpha = neg_log10_p)) +
  scale_size_continuous(range = c(2, 7), breaks = sort(unique(plot_df$target_hits))) +
  scale_alpha_continuous(range = c(0.55, 1), guide = "none") +
  labs(
    title = "A priori TFBS motif enrichment in the 18 target promoters",
    subtitle = subtitle,
    x = "log2 odds ratio vs background promoters",
    y = NULL,
    size = "Target hits",
    color = "Motif family"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(outdir, paste0(prefix, "_dotplot.png")), dotplot, width = 9.5, height = 7.2, dpi = 320)
ggsave(file.path(outdir, paste0(prefix, "_dotplot.pdf")), dotplot, width = 9.5, height = 7.2)

family_best <- do.call(rbind, lapply(split(x, x$family), function(z) {
  z[order(z$pvalue_enrichment, -z$log2_odds_ratio_haldane), ][1, ]
}))
family_best <- family_best[order(family_best$pvalue_enrichment), ]
write.table(
  family_best,
  file.path(outdir, paste0(prefix, "_best_by_family.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  x[order(x$pvalue_enrichment), ],
  file.path(outdir, paste0(prefix, "_ranked.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Wrote TFBS figure outputs to ", normalizePath(outdir))
