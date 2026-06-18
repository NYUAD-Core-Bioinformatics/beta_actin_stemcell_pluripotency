suppressPackageStartupMessages({
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args) >= 1) args[[1]] else "results/atac_tfbs/edgeR_no_WT3_KO2/atac_tfbs_enrichment_best_by_family.tsv"
outdir <- if (length(args) >= 2) args[[2]] else dirname(infile)
prefix <- if (length(args) >= 3) args[[3]] else "atac_tfbs_family_heatmap"

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
x <- read.delim(infile, stringsAsFactors = FALSE, check.names = FALSE)
x <- x[x$target_total > 0, ]
x$sig <- x$fdr_bh_within_set < 0.05
x$plot_value <- ifelse(x$sig, x$log2_odds_ratio_haldane, NA_real_)
x$label <- ifelse(x$sig, x$motif_name, "")

set_levels <- c("KO_vs_WT_gain", "KO_vs_WT_loss", "NLS_vs_WT_gain", "NLS_vs_WT_loss")
family_levels <- c("AP-1", "SRF", "KLF/SP", "STAT", "TEAD/YAP", "PAX", "CDX", "MEF2", "RUNX", "SMAD", "HAND", "T-box")
x <- x[x$set_name %in% set_levels & x$family %in% family_levels, ]
x$set_name <- factor(x$set_name, levels = set_levels)
x$family <- factor(x$family, levels = rev(family_levels))

p <- ggplot(x, aes(set_name, family, fill = plot_value)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = label), size = 3.1, lineheight = 0.9) +
  scale_fill_gradient(
    low = "#f7fbff",
    high = "#08519c",
    na.value = "grey93",
    name = "Best motif\nlog2 OR",
    limits = c(0, max(x$plot_value, na.rm = TRUE))
  ) +
  labs(
    title = "Best enriched TFBS family per differential ATAC peak set",
    subtitle = "Cell text shows best JASPAR motif per family when FDR < 0.05",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(outdir, paste0(prefix, ".png")), p, width = 8.8, height = 6.2, dpi = 320)
ggsave(file.path(outdir, paste0(prefix, ".pdf")), p, width = 8.8, height = 6.2)

message("Wrote ATAC TFBS family heatmap to ", normalizePath(outdir))
