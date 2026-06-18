suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
reviewed_file <- if (length(args) >= 1) args[[1]] else "Supplementary table 1 - D0 RNAseq REVIEWED.csv"
de_dir <- if (length(args) >= 2) args[[2]] else "results/rna_d0_deseq2_replicate_condition"
outdir <- if (length(args) >= 3) args[[3]] else "results/rna_de_comparison_figures"
model_label <- if (length(args) >= 4) args[[4]] else "DESeq2 ~ replicate + condition"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

target_groups <- list(
  "ECM / niche" = c("Col1a1", "Col1a2", "Hapln1", "Tnc", "Slit1", "Col4a6", "Col4a5"),
  "Pluripotency / lineage TFs" = c("Stat3", "Klf5", "Hand1", "Pax6", "T", "Cdx2"),
  "Mechanosensing / adhesion" = c("Itgav", "Vcl", "Piezo1", "Lmna", "Itga1")
)
target_map <- data.frame(
  target_order = seq_along(unlist(target_groups, use.names = FALSE)),
  gene_group = rep(names(target_groups), lengths(target_groups)),
  gene_name = unlist(target_groups, use.names = FALSE),
  stringsAsFactors = FALSE
)

num <- function(x) {
  if (is.numeric(x)) {
    return(x)
  }
  x <- trimws(as.character(x))
  x[x == "" | x == "NA"] <- NA
  as.numeric(gsub(",", ".", x, fixed = TRUE))
}

read_reviewed <- function(path) {
  x <- read.delim(
    path,
    sep = ";",
    dec = ",",
    header = TRUE,
    check.names = TRUE,
    stringsAsFactors = FALSE
  )
  needed <- c("ensembl_gene_id", "gene_name", "gene_biotype", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")
  missing <- setdiff(needed, colnames(x))
  if (length(missing) > 0) {
    stop("Reviewed CSV is missing expected columns: ", paste(missing, collapse = ", "))
  }
  x <- x[, needed]
  colnames(x) <- c("gene_id", "gene_name", "gene_biotype", "reviewed_baseMean", "reviewed_log2FC", "reviewed_lfcSE", "reviewed_pvalue", "reviewed_padj")
  x$reviewed_baseMean <- num(x$reviewed_baseMean)
  x$reviewed_log2FC <- num(x$reviewed_log2FC)
  x$reviewed_lfcSE <- num(x$reviewed_lfcSE)
  x$reviewed_pvalue <- num(x$reviewed_pvalue)
  x$reviewed_padj <- num(x$reviewed_padj)
  x <- x[!is.na(x$gene_id) & x$gene_id != "", ]
  x
}

read_deseq2 <- function(path, contrast_label) {
  x <- read.delim(path, sep = "\t", stringsAsFactors = FALSE)
  x$log2FoldChange <- num(x$log2FoldChange)
  x$pvalue <- num(x$pvalue)
  x$padj <- num(x$padj)
  x$baseMean <- num(x$baseMean)
  data.frame(
    gene_id = x$gene_id,
    ours_baseMean = x$baseMean,
    ours_log2FC = x$log2FoldChange,
    ours_pvalue = x$pvalue,
    ours_padj = x$padj,
    contrast = contrast_label,
    stringsAsFactors = FALSE
  )
}

reviewed <- read_reviewed(reviewed_file)

contrasts <- data.frame(
  contrast = c("KO vs WT", "NLS vs WT", "NLS vs KO"),
  file = c("rna_d0_DESeq2_KO_vs_WT.tsv", "rna_d0_DESeq2_NLS_vs_WT.tsv", "rna_d0_DESeq2_NLS_vs_KO.tsv"),
  stringsAsFactors = FALSE
)

merged_list <- lapply(seq_len(nrow(contrasts)), function(i) {
  ours <- read_deseq2(file.path(de_dir, contrasts$file[i]), contrasts$contrast[i])
  z <- merge(reviewed, ours, by = "gene_id", all = FALSE, sort = FALSE)
  z$contrast <- contrasts$contrast[i]
  z$is_target <- z$gene_name %in% target_map$gene_name
  z$direction <- ifelse(sign(z$reviewed_log2FC) == sign(z$ours_log2FC), "same sign", "opposite sign")
  z
})
merged <- do.call(rbind, merged_list)
merged$contrast <- factor(merged$contrast, levels = contrasts$contrast)
merged$direction <- factor(merged$direction, levels = c("same sign", "opposite sign"))

metric_rows <- lapply(split(merged, merged$contrast), function(x) {
  data.frame(
    contrast = as.character(x$contrast[1]),
    overlap_genes = nrow(x),
    pearson_r = cor(x$reviewed_log2FC, x$ours_log2FC, method = "pearson", use = "complete.obs"),
    spearman_r = cor(x$reviewed_log2FC, x$ours_log2FC, method = "spearman", use = "complete.obs"),
    same_sign_n = sum(x$direction == "same sign", na.rm = TRUE),
    opposite_sign_n = sum(x$direction == "opposite sign", na.rm = TRUE),
    same_sign_pct = mean(x$direction == "same sign", na.rm = TRUE) * 100,
    reviewed_fdr_0_05 = sum(!is.na(x$reviewed_padj) & x$reviewed_padj < 0.05),
    ours_fdr_0_05 = sum(!is.na(x$ours_padj) & x$ours_padj < 0.05),
    both_fdr_0_05 = sum(!is.na(x$reviewed_padj) & x$reviewed_padj < 0.05 & !is.na(x$ours_padj) & x$ours_padj < 0.05),
    stringsAsFactors = FALSE
  )
})
metrics <- do.call(rbind, metric_rows)
metrics$label <- sprintf(
  "n = %s\nPearson r = %.2f\nsame sign = %.0f%%",
  format(metrics$overlap_genes, big.mark = ","),
  metrics$pearson_r,
  metrics$same_sign_pct
)
metrics$contrast <- factor(metrics$contrast, levels = contrasts$contrast)

write.table(
  metrics,
  file.path(outdir, "reviewed_vs_reconstructed_DESeq2_metrics.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  merged,
  file.path(outdir, "reviewed_vs_reconstructed_DESeq2_joined.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

scatter <- ggplot(merged, aes(reviewed_log2FC, ours_log2FC)) +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey55") +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "grey55") +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.35, linetype = "dashed", color = "grey35") +
  geom_point(aes(color = direction), alpha = 0.45, size = 1.1) +
  geom_point(
    data = subset(merged, is_target),
    aes(fill = direction),
    shape = 21,
    color = "black",
    size = 3,
    stroke = 0.25
  ) +
  geom_text_repel(
    data = subset(merged, is_target),
    aes(label = gene_name),
    size = 3,
    min.segment.length = 0,
    max.overlaps = Inf,
    box.padding = 0.35,
    seed = 7,
    show.legend = FALSE
  ) +
  geom_label(
    data = metrics,
    aes(x = -Inf, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = -0.05,
    vjust = 1.05,
    size = 3,
    linewidth = 0,
    fill = "white",
    alpha = 0.9
  ) +
  facet_wrap(~ contrast, nrow = 1) +
  scale_color_manual(values = c("same sign" = "#4667A8", "opposite sign" = "#C75B45")) +
  scale_fill_manual(values = c("same sign" = "#9FB7E5", "opposite sign" = "#E8A092")) +
  labs(
    title = "Provided reviewed RNA DE vs reconstructed D0 DESeq2",
    subtitle = paste0("Our reconstruction: ", model_label, ". Dashed line marks exact log2FC agreement."),
    x = "Provided reviewed CSV log2FC",
    y = "Reconstructed DESeq2 log2FC",
    color = "Direction",
    fill = "Direction"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey92", color = NA),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(outdir, "reviewed_vs_reconstructed_lfc_scatter.png"), scatter, width = 12, height = 4.6, dpi = 320)
ggsave(file.path(outdir, "reviewed_vs_reconstructed_lfc_scatter.pdf"), scatter, width = 12, height = 4.6)

target_compact <- read.delim(
  file.path(de_dir, "rna_d0_target_genes_DESeq2_compact.tsv"),
  sep = "\t",
  stringsAsFactors = FALSE
)
target_compact <- merge(target_map, target_compact, by = "gene_name", all.x = TRUE, sort = FALSE)
target_compact$target_order <- target_compact$target_order.x
target_compact$gene_group <- target_compact$gene_group.x
target_compact <- target_compact[order(target_compact$target_order), ]

reviewed_target <- merge(
  target_map,
  reviewed[, c("gene_id", "gene_name", "reviewed_log2FC", "reviewed_pvalue", "reviewed_padj")],
  by = "gene_name",
  all.x = TRUE,
  sort = FALSE
)

target_rows <- list()
for (i in seq_len(nrow(target_map))) {
  gene <- target_map$gene_name[i]
  group <- target_map$gene_group[i]
  order <- target_map$target_order[i]
  r <- reviewed_target[reviewed_target$gene_name == gene, , drop = FALSE]
  tc <- target_compact[target_compact$gene_name == gene, , drop = FALSE]

  target_rows[[length(target_rows) + 1]] <- data.frame(
    target_order = order,
    gene_group = group,
    gene_name = gene,
    source = "Provided reviewed CSV",
    log2FC = if (nrow(r) > 0) r$reviewed_log2FC[1] else NA_real_,
    pvalue = if (nrow(r) > 0) r$reviewed_pvalue[1] else NA_real_,
    padj = if (nrow(r) > 0) r$reviewed_padj[1] else NA_real_,
    stringsAsFactors = FALSE
  )

  for (contrast in contrasts$contrast) {
    prefix <- switch(
      contrast,
      "KO vs WT" = "KO_vs_WT",
      "NLS vs WT" = "NLS_vs_WT",
      "NLS vs KO" = "NLS_vs_KO"
    )
    target_rows[[length(target_rows) + 1]] <- data.frame(
      target_order = order,
      gene_group = group,
      gene_name = gene,
      source = paste("Our", contrast),
      log2FC = if (nrow(tc) > 0) num(tc[[paste0(prefix, "_log2FoldChange")]][1]) else NA_real_,
      pvalue = if (nrow(tc) > 0) num(tc[[paste0(prefix, "_pvalue")]][1]) else NA_real_,
      padj = if (nrow(tc) > 0) num(tc[[paste0(prefix, "_padj")]][1]) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}
target_long <- do.call(rbind, target_rows)
target_long$sig <- !is.na(target_long$padj) & target_long$padj < 0.05
target_long$missing_reason <- ifelse(is.na(target_long$log2FC), "not tested / not present", "available")
target_long$gene_name <- factor(target_long$gene_name, levels = target_map$gene_name)
target_long$source <- factor(
  target_long$source,
  levels = c("Provided reviewed CSV", "Our KO vs WT", "Our NLS vs WT", "Our NLS vs KO")
)
target_long$gene_group <- factor(target_long$gene_group, levels = names(target_groups))

write.table(
  target_long,
  file.path(outdir, "target_gene_reviewed_vs_reconstructed_DESeq2.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

max_abs <- max(abs(target_long$log2FC), na.rm = TRUE)
heat <- ggplot(target_long, aes(gene_name, source, fill = log2FC)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_point(
    data = subset(target_long, sig),
    aes(gene_name, source),
    inherit.aes = FALSE,
    shape = 8,
    size = 2.4,
    color = "black"
  ) +
  geom_text(
    data = subset(target_long, is.na(log2FC)),
    aes(label = "NA"),
    size = 2.5,
    color = "grey35"
  ) +
  facet_grid(. ~ gene_group, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(
    low = "#3767A6",
    mid = "white",
    high = "#C94F3D",
    midpoint = 0,
    limits = c(-max_abs, max_abs),
    na.value = "grey90"
  ) +
  labs(
    title = "18-gene set: provided reviewed CSV vs reconstructed D0 DESeq2",
    subtitle = "Asterisks mark FDR < 0.05. Grey NA tiles are genes/contrasts absent after filtering or absent from the reviewed file.",
    x = NULL,
    y = NULL,
    fill = "log2FC"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey92", color = NA),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(outdir, "target_gene_lfc_heatmap.png"), heat, width = 12, height = 4.8, dpi = 320)
ggsave(file.path(outdir, "target_gene_lfc_heatmap.pdf"), heat, width = 12, height = 4.8)

coverage <- data.frame(
  category = c(
    "18-gene set",
    "Reviewed CSV rows",
    "Reviewed CSV target genes present",
    "Our target genes tested in at least one contrast",
    "Overlap reviewed vs our tested genes"
  ),
  count = c(
    length(target_map$gene_name),
    nrow(reviewed),
    sum(target_map$gene_name %in% reviewed$gene_name),
    length(unique(target_long$gene_name[!is.na(target_long$log2FC) & target_long$source != "Provided reviewed CSV"])),
    length(intersect(reviewed$gene_id, unique(merged$gene_id)))
  )
)
write.table(
  coverage,
  file.path(outdir, "comparison_coverage_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Wrote comparison figures and tables to ", normalizePath(outdir))
