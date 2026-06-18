#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
indir <- if (length(args) >= 1) args[[1]] else "results/deeper_motif_enrichment/edgeR_no_WT3_KO2"
outdir <- indir

read_tsv <- function(path) {
  read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
}

cap <- function(x, lo, hi) {
  pmax(lo, pmin(hi, x))
}

q_label <- function(x) {
  ifelse(is.na(x), "", ifelse(x < 0.05, "*", ifelse(x < 0.10, ".", "")))
}

theme_motif <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 3),
      plot.subtitle = element_text(size = base_size + 1),
      axis.title = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "right"
    )
}

family <- read_tsv(file.path(indir, "matched_family_enrichment.tsv"))
motif <- read_tsv(file.path(indir, "matched_motif_enrichment.tsv"))
motif_best <- read_tsv(file.path(indir, "matched_motif_enrichment_best_by_family.tsv"))
sets <- read_tsv(file.path(indir, "matched_set_summary.tsv"))
target_peaks <- read_tsv(file.path(indir, "target_linked_da_peaks.tsv"))
tf <- read_tsv(file.path(indir, "tf_candidate_rna_support.tsv"))
target_table <- read_tsv("results/rna_d0_deseq2_replicate_condition/rna_d0_target_genes_DESeq2_compact.tsv")

family_levels <- c("AP-1", "SRF", "KLF/SP", "STAT", "TEAD/YAP", "PAX", "CDX", "MEF2", "RUNX", "SMAD", "T-box", "HAND")
global_set_order <- c(
  "global_KO_vs_WT_gain", "global_KO_vs_WT_loss",
  "global_NLS_vs_WT_gain", "global_NLS_vs_WT_loss"
)
global_set_labels <- c(
  "KO gained", "KO lost",
  "NLS gained", "NLS lost"
)
names(global_set_labels) <- global_set_order

target_set_order <- c(
  "target_linked_KO_vs_WT_gain", "target_linked_KO_vs_WT_loss",
  "target_linked_NLS_vs_WT_gain", "target_linked_NLS_vs_WT_loss"
)
target_set_labels <- c(
  "KO gained", "KO lost",
  "NLS gained", "NLS lost"
)
names(target_set_labels) <- target_set_order

global_family <- motif_best[motif_best$set_name %in% global_set_order & motif_best$family %in% family_levels, ]
global_family$set_label <- factor(global_set_labels[global_family$set_name], levels = global_set_labels)
global_family$family <- factor(global_family$family, levels = rev(family_levels))
global_family$log2OR_cap <- cap(global_family$log2_odds_ratio_haldane, -2, 2)
global_family$sig <- q_label(global_family$fdr_bh_within_set)

global_sets <- sets[sets$set_name %in% global_set_order, ]
global_sets$set_label <- factor(global_set_labels[global_sets$set_name], levels = global_set_labels)
global_sets$direction <- factor(global_sets$direction, levels = c("gain", "loss"))

p_global_size <- ggplot(global_sets, aes(set_label, target_peaks, fill = direction)) +
  geom_col(width = 0.72, color = "grey30", linewidth = 0.2) +
  geom_text(aes(label = comma(target_peaks)), vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = c(gain = "#b23a48", loss = "#386cb0")) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.13))) +
  labs(
    title = "Global DA peak sets",
    subtitle = "QC-clean edgeR model"
  ) +
  theme_motif() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

p_global_heat <- ggplot(global_family, aes(set_label, family, fill = log2OR_cap)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sig), size = 5, fontface = "bold") +
  scale_fill_gradient2(
    low = "#386cb0", mid = "white", high = "#b2182b",
    midpoint = 0, limits = c(-2, 2), oob = squish,
    name = "log2 OR\n(capped)"
  ) +
  labs(
    title = "Matched-background motif enrichment",
    subtitle = "Best motif per family; * FDR < 0.05; . FDR < 0.10"
  ) +
  theme_motif() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

figure_1 <- p_global_size / p_global_heat + plot_layout(heights = c(0.55, 1.45)) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(outdir, "figure_1_global_matched_family_enrichment.png"), figure_1, width = 10.5, height = 9, dpi = 300)
ggsave(file.path(outdir, "figure_1_global_matched_family_enrichment.pdf"), figure_1, width = 10.5, height = 9)

target_family <- family[family$set_name %in% target_set_order & family$family %in% family_levels, ]
target_family$set_label <- factor(target_set_labels[target_family$set_name], levels = target_set_labels)
target_family$family <- factor(target_family$family, levels = rev(family_levels))
target_family$log2OR_cap <- cap(target_family$log2_odds_ratio_haldane, -2, 2)
target_family$label <- ifelse(target_family$fdr_bh_within_set < 0.25, sprintf("q=%.2f", target_family$fdr_bh_within_set), "")

target_sets <- sets[sets$set_name %in% target_set_order, ]
target_n <- setNames(target_sets$target_peaks, target_sets$set_name)
target_x_labels <- target_set_labels
target_x_labels[names(target_x_labels) %in% names(target_n)] <- paste0(
  target_set_labels[names(target_x_labels) %in% names(target_n)],
  "\n(n=", target_n[names(target_x_labels) %in% names(target_n)], ")"
)

p_target_heat <- ggplot(target_family, aes(set_label, family, fill = log2OR_cap)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = label), size = 2.9) +
  scale_x_discrete(labels = target_x_labels) +
  scale_fill_gradient2(
    low = "#386cb0", mid = "white", high = "#b2182b",
    midpoint = 0, limits = c(-2, 2), oob = squish,
    name = "log2 OR\n(capped)"
  ) +
  labs(
    title = "18-gene-linked DA peaks",
    subtitle = "Same-direction DA matched background; q labels shown when FDR < 0.25"
  ) +
  theme_motif() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

target_peaks$contrast_direction <- paste(target_peaks$contrast, target_peaks$direction, sep = "_")
target_peaks$set_label <- paste(
  ifelse(target_peaks$contrast == "KO_vs_WT", "KO", "NLS"),
  ifelse(target_peaks$direction == "gain", "gained", "lost")
)
target_peaks$set_label <- factor(target_peaks$set_label, levels = target_set_labels)

peak_gene_rows <- unique(target_peaks[, c("gene", "peak_id", "set_label", "peak_logFC")])
count_df <- aggregate(peak_id ~ gene + set_label, peak_gene_rows, function(x) length(unique(x)))
names(count_df)[names(count_df) == "peak_id"] <- "n_peaks"
mean_df <- aggregate(peak_logFC ~ gene + set_label, peak_gene_rows, mean)
gene_map <- merge(count_df, mean_df, by = c("gene", "set_label"), all = TRUE)
gene_order <- target_table$gene_name
gene_map$gene <- factor(gene_map$gene, levels = rev(gene_order))
gene_map$mean_logFC_cap <- cap(gene_map$peak_logFC, -3, 3)

p_target_gene_map <- ggplot(gene_map, aes(set_label, gene, fill = mean_logFC_cap)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = n_peaks), size = 2.7) +
  scale_fill_gradient2(
    low = "#386cb0", mid = "white", high = "#b2182b",
    midpoint = 0, limits = c(-3, 3), oob = squish,
    name = "mean peak\nlog2FC"
  ) +
  labs(
    title = "Linked DA peaks per target gene",
    subtitle = "Numbers are unique reconstructed consensus peaks"
  ) +
  theme_motif() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

figure_2 <- p_target_heat / p_target_gene_map + plot_layout(heights = c(1.1, 1.25)) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(outdir, "figure_2_target_linked_family_enrichment.png"), figure_2, width = 10.5, height = 11, dpi = 300)
ggsave(file.path(outdir, "figure_2_target_linked_family_enrichment.pdf"), figure_2, width = 10.5, height = 11)

tf_global <- tf[grepl("^global_", tf$set_name) &
  tf$expression_support %in% c("TF_RNA_up_with_open_peaks", "TF_RNA_down_with_lost_peaks") &
  tf$motif_fdr < 0.05, ]

tf_global$set_label <- factor(global_set_labels[tf_global$set_name], levels = global_set_labels)
tf_global$neg_log10_motif_fdr <- -log10(pmax(tf_global$motif_fdr, .Machine$double.xmin))

tf_global <- tf_global[order(tf_global$set_name, tf_global$motif_fdr), ]
tf_global$key <- paste(tf_global$set_name, tf_global$tf_gene, sep = "|")
tf_global <- tf_global[!duplicated(tf_global$key), ]

keep <- unlist(lapply(split(tf_global, tf_global$set_name), function(d) {
  head(d[order(d$motif_fdr), "key"], 10)
}), use.names = FALSE)
tf_plot <- tf_global[tf_global$key %in% keep, ]

tf_rank <- aggregate(neg_log10_motif_fdr ~ tf_gene, tf_plot, max)
tf_rank <- tf_rank[order(tf_rank$neg_log10_motif_fdr), ]
tf_plot$tf_gene <- factor(tf_plot$tf_gene, levels = tf_rank$tf_gene)
tf_plot$family <- factor(tf_plot$family, levels = family_levels)

p_tf <- ggplot(tf_plot, aes(set_label, tf_gene)) +
  geom_point(aes(size = neg_log10_motif_fdr, color = tf_rna_log2FC), alpha = 0.9) +
  facet_grid(family ~ ., scales = "free_y", space = "free_y") +
  scale_color_gradient2(low = "#386cb0", mid = "white", high = "#b2182b", midpoint = 0, name = "TF RNA\nlog2FC") +
  scale_size_continuous(name = "-log10\nmotif FDR", range = c(2, 7)) +
  labs(
    title = "RNA-supported candidate TFs",
    subtitle = "Best motif per TF and global set; only motif-enriched rows with concordant TF RNA direction"
  ) +
  theme_motif(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.2)
  )

ggsave(file.path(outdir, "figure_3_tf_candidate_rna_support.png"), p_tf, width = 9, height = 11, dpi = 300)
ggsave(file.path(outdir, "figure_3_tf_candidate_rna_support.pdf"), p_tf, width = 9, height = 11)

message("Wrote deeper motif enrichment figures to ", normalizePath(outdir))
