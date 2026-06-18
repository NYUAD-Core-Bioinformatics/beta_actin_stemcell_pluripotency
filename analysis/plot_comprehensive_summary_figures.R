suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
})

outdir <- "results/figures_summary"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

theme_pg <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey92", color = "grey55"),
      strip.text = element_text(face = "bold"),
      legend.position = "right"
    )
}

save_plot <- function(plot, name, width, height) {
  ggsave(file.path(outdir, paste0(name, ".png")), plot, width = width, height = height, dpi = 320)
  ggsave(file.path(outdir, paste0(name, ".pdf")), plot, width = width, height = height)
}

to_num <- function(x) suppressWarnings(as.numeric(x))

target_order <- c(
  "Col1a1", "Col1a2", "Hapln1", "Tnc", "Slit1", "Col4a6", "Col4a5",
  "Stat3", "Klf5", "Hand1", "Pax6", "T", "Cdx2",
  "Itgav", "Vcl", "Piezo1", "Lmna", "Itga1"
)

family_levels <- c(
  "AP-1", "SRF", "KLF/SP", "STAT", "TEAD/YAP", "PAX", "CDX",
  "MEF2", "RUNX", "SMAD", "HAND", "T-box"
)

program_map <- data.frame(
  family = family_levels,
  program = c(
    "Open/gained ATAC", "Open/gained ATAC",
    rep("Closed/lost ATAC", length(family_levels) - 2)
  ),
  stringsAsFactors = FALSE
)

# -----------------------------------------------------------------------------
# Figure 1: global ATAC + motif overview
# -----------------------------------------------------------------------------

samples <- read.delim("analysis/atac_reanalysis_samples.tsv", stringsAsFactors = FALSE, check.names = FALSE)
samples <- samples[!(samples$sample_id %in% c("WT3", "KO2")), ]
samples$condition <- factor(samples$condition, levels = c("WT", "KO", "NLS"))

counts <- read.delim("results/atac_reanalysis/counts/consensus_fragment_counts.tsv", stringsAsFactors = FALSE, check.names = FALSE)
count_mat <- as.matrix(counts[, samples$sample_id, drop = FALSE])
rownames(count_mat) <- counts$peak_id
storage.mode(count_mat) <- "integer"

y <- DGEList(counts = count_mat, samples = samples)
y <- y[filterByExpr(y, group = samples$condition, min.count = 10), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
lcpm <- cpm(y, log = TRUE, prior.count = 2)
vars <- apply(lcpm, 1, var)
top_idx <- order(vars, decreasing = TRUE)[seq_len(min(5000, length(vars)))]
pca <- prcomp(t(lcpm[top_idx, , drop = FALSE]), scale. = TRUE)
pct <- 100 * (pca$sdev^2 / sum(pca$sdev^2))
pca_df <- data.frame(
  sample_id = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  samples[, c("condition", "replicate")],
  row.names = NULL
)

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = condition, label = sample_id)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3.2, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = c(WT = "#333333", KO = "#d95f02", NLS = "#1b9e77")) +
  labs(
    title = "ATAC peak-count structure",
    subtitle = "QC-clean model excludes WT3 and KO2",
    x = paste0("PC1 (", round(pct[1]), "%)"),
    y = paste0("PC2 (", round(pct[2]), "%)"),
    color = NULL
  ) +
  theme_pg()

set_summary <- read.delim("results/atac_tfbs/edgeR_no_WT3_KO2/set_summary.tsv", stringsAsFactors = FALSE)
set_summary <- set_summary[set_summary$contrast %in% c("KO_vs_WT", "NLS_vs_WT"), ]
set_summary$signed_n <- ifelse(set_summary$direction == "gain", set_summary$n_peaks, -set_summary$n_peaks)
set_summary$contrast <- factor(set_summary$contrast, levels = c("KO_vs_WT", "NLS_vs_WT"))
set_summary$direction <- factor(set_summary$direction, levels = c("gain", "loss"))

p_counts <- ggplot(set_summary, aes(contrast, signed_n, fill = direction)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept = 0, color = "grey35", linewidth = 0.3) +
  geom_text(
    aes(label = comma(n_peaks), vjust = ifelse(signed_n > 0, -0.35, 1.25)),
    size = 3.1
  ) +
  scale_fill_manual(values = c(gain = "#d95f02", loss = "#377eb8"), labels = c("Gained accessibility", "Lost accessibility")) +
  scale_y_continuous(labels = function(x) comma(abs(x)), expand = expansion(mult = c(0.12, 0.12))) +
  labs(
    title = "Differential ATAC peak sets",
    subtitle = "edgeR QL, FDR < 0.05",
    x = NULL,
    y = "Peaks",
    fill = NULL
  ) +
  theme_pg()

family_best <- read.delim("results/atac_tfbs/edgeR_no_WT3_KO2/atac_tfbs_enrichment_best_by_family.tsv", stringsAsFactors = FALSE, check.names = FALSE)
family_best <- family_best[family_best$set_name %in% c("KO_vs_WT_gain", "KO_vs_WT_loss", "NLS_vs_WT_gain", "NLS_vs_WT_loss"), ]
family_best <- family_best[family_best$family %in% family_levels, ]
family_best$sig <- family_best$fdr_bh_within_set < 0.05
family_best$plot_value <- ifelse(family_best$sig, family_best$log2_odds_ratio_haldane, NA_real_)
family_best$label <- ifelse(family_best$sig, family_best$motif_name, "")
family_best$set_name <- factor(family_best$set_name, levels = c("KO_vs_WT_gain", "KO_vs_WT_loss", "NLS_vs_WT_gain", "NLS_vs_WT_loss"))
family_best$family <- factor(family_best$family, levels = rev(family_levels))

p_family <- ggplot(family_best, aes(set_name, family, fill = plot_value)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = label), size = 2.8) +
  scale_fill_gradient(low = "#f7fbff", high = "#08519c", na.value = "grey92", name = "Best motif\nlog2 OR") +
  labs(
    title = "Best enriched motif family",
    subtitle = "Cell text = strongest JASPAR motif in family",
    x = NULL,
    y = NULL
  ) +
  theme_pg() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

motifs <- read.delim("results/atac_tfbs/edgeR_no_WT3_KO2/atac_motif_enrichment.tsv", stringsAsFactors = FALSE, check.names = FALSE)
motifs <- motifs[motifs$set_name %in% c("KO_vs_WT_gain", "KO_vs_WT_loss", "NLS_vs_WT_gain", "NLS_vs_WT_loss"), ]
motifs <- motifs[order(motifs$set_name, motifs$fdr_bh_within_set, motifs$pvalue_enrichment, -motifs$log2_odds_ratio_haldane), ]
motif_top <- do.call(rbind, lapply(split(motifs, motifs$set_name), function(z) head(z, 8)))
motif_top$neg_log10_fdr <- -log10(pmax(motif_top$fdr_bh_within_set, .Machine$double.xmin))
motif_top$motif_set <- paste(motif_top$motif_name, motif_top$set_name, sep = " | ")
motif_top$motif_set <- factor(motif_top$motif_set, levels = rev(unique(motif_top$motif_set)))

p_top <- ggplot(motif_top, aes(log2_odds_ratio_haldane, motif_set, color = family, size = target_hit_fraction)) +
  geom_vline(xintercept = 0, color = "grey55", linewidth = 0.3) +
  geom_point(alpha = 0.88) +
  facet_grid(set_name ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(2, 6)) +
  labs(
    title = "Top enriched motifs",
    subtitle = "Background = all tested ATAC peaks",
    x = "log2 odds ratio",
    y = NULL,
    color = NULL,
    size = "Target\nhit fraction"
  ) +
  theme_pg(9.5) +
  theme(strip.text.y = element_text(angle = 0))

fig_global <- (p_pca | p_counts) / (p_family | p_top) +
  plot_annotation(tag_levels = "A")
save_plot(fig_global, "figure_1_global_atac_tfbs_overview", width = 15.5, height = 12)

# -----------------------------------------------------------------------------
# Figure 2: target gene RNA + promoter ATAC
# -----------------------------------------------------------------------------

rna <- read.delim("results/rna_d0_deseq2_replicate_condition/rna_d0_target_genes_DESeq2_compact.tsv", stringsAsFactors = FALSE, check.names = FALSE)
rna$gene_name <- factor(rna$gene_name, levels = rev(target_order))

rna_long <- do.call(rbind, lapply(c("KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO"), function(contrast) {
  data.frame(
    gene = as.character(rna$gene_name),
    group = rna$gene_group,
    contrast = contrast,
    logFC = to_num(rna[[paste0(contrast, "_log2FoldChange")]]),
    padj = to_num(rna[[paste0(contrast, "_padj")]]),
    stringsAsFactors = FALSE
  )
}))
rna_long$gene <- factor(rna_long$gene, levels = rev(target_order))
rna_long$contrast <- factor(rna_long$contrast, levels = c("KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO"))
rna_long$sig_label <- ifelse(!is.na(rna_long$padj) & rna_long$padj < 0.05, "*", "")

p_rna_heat <- ggplot(rna_long, aes(contrast, gene, fill = pmax(pmin(logFC, 5), -5))) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sig_label), size = 4) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, na.value = "grey88", name = "RNA\nlog2FC\n(capped)") +
  labs(
    title = "18-gene RNA response",
    subtitle = "DESeq2 D0 RNA-seq; * FDR < 0.05",
    x = NULL,
    y = NULL
  ) +
  theme_pg() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

atac <- read.delim("results/atac_reanalysis/target_promoter_gene_DA_summary.tsv", stringsAsFactors = FALSE, check.names = FALSE)
atac$gene <- factor(atac$gene, levels = rev(target_order))
atac_long <- do.call(rbind, lapply(c("KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO"), function(contrast) {
  data.frame(
    gene = as.character(atac$gene),
    group = atac$panel,
    contrast = contrast,
    logFC = to_num(atac[[paste0("no_WT3_KO2_", contrast, "_best_logFC")]]),
    fdr = to_num(atac[[paste0("no_WT3_KO2_", contrast, "_min_FDR")]]),
    n_promoter_peaks = to_num(atac$n_consensus_peaks_overlapping_promoter),
    stringsAsFactors = FALSE
  )
}))
atac_long$gene <- factor(atac_long$gene, levels = rev(target_order))
atac_long$contrast <- factor(atac_long$contrast, levels = c("KO_vs_WT", "NLS_vs_WT", "NLS_vs_KO"))
atac_long$sig_label <- ifelse(!is.na(atac_long$fdr) & atac_long$fdr < 0.05, "*", "")

p_atac_heat <- ggplot(atac_long, aes(contrast, gene, fill = pmax(pmin(logFC, 2.5), -2.5))) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sig_label), size = 4) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, na.value = "grey88", name = "Promoter\nATAC\nlog2FC\n(capped)") +
  labs(
    title = "18-gene proximal promoter ATAC",
    subtitle = "TSS -1 kb/+100 bp overlaps; * FDR < 0.05; grey = no promoter peak/no test",
    x = NULL,
    y = NULL
  ) +
  theme_pg() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

scatter_df <- merge(
  rna_long[rna_long$contrast %in% c("KO_vs_WT", "NLS_vs_WT"), c("gene", "group", "contrast", "logFC", "padj")],
  atac_long[atac_long$contrast %in% c("KO_vs_WT", "NLS_vs_WT"), c("gene", "contrast", "logFC", "fdr", "n_promoter_peaks")],
  by = c("gene", "contrast"),
  suffixes = c("_rna", "_atac"),
  all = TRUE
)
scatter_df <- scatter_df[!is.na(scatter_df$logFC_atac) & !is.na(scatter_df$logFC_rna), ]
scatter_df$gene <- as.character(scatter_df$gene)
scatter_df$contrast <- factor(scatter_df$contrast, levels = c("KO_vs_WT", "NLS_vs_WT"))
scatter_df$sig_class <- ifelse(scatter_df$fdr < 0.05 & scatter_df$padj < 0.05, "RNA + promoter ATAC", ifelse(scatter_df$padj < 0.05, "RNA only", ifelse(scatter_df$fdr < 0.05, "promoter ATAC only", "not significant")))

p_scatter <- ggplot(scatter_df, aes(logFC_atac, logFC_rna, color = sig_class, label = gene)) +
  geom_hline(yintercept = 0, color = "grey65", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey65", linewidth = 0.3) +
  geom_point(size = 2.4, alpha = 0.85) +
  geom_text_repel(size = 2.8, max.overlaps = Inf, show.legend = FALSE) +
  facet_wrap(~ contrast, nrow = 1) +
  scale_color_manual(values = c("RNA + promoter ATAC" = "#7b3294", "RNA only" = "#d95f02", "promoter ATAC only" = "#1b9e77", "not significant" = "grey45")) +
  labs(
    title = "RNA versus proximal promoter accessibility",
    subtitle = "Only genes with a promoter-overlapping consensus peak are plotted",
    x = "Promoter ATAC log2FC",
    y = "RNA log2FC",
    color = NULL
  ) +
  theme_pg()

fig_targets <- (p_rna_heat | p_atac_heat) / p_scatter +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "A")
save_plot(fig_targets, "figure_2_target_genes_rna_promoter_atac", width = 14, height = 11)

# -----------------------------------------------------------------------------
# Figure 3: target genes in supplied quadrant/integration tables
# -----------------------------------------------------------------------------

read_integration <- function(path, contrast) {
  if (!file.exists(path)) {
    return(data.frame())
  }
  x <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  x <- x[x$Gene %in% target_order, ]
  if (!("Contrast" %in% colnames(x))) x$Contrast <- contrast
  x
}

integ <- rbind(
  read_integration("SuppTable_Integration_KO_vs_WT.tsv", "KO_vs_WT"),
  read_integration("SuppTable_Integration_NLS_vs_WT.tsv", "NLS_vs_WT")
)

if (nrow(integ) > 0) {
  integ$Gene <- factor(integ$Gene, levels = rev(target_order))
  integ$Contrast <- factor(integ$Contrast, levels = c("KO_vs_WT", "NLS_vs_WT"))
  integ$ATAC_log2FC <- to_num(integ$ATAC_log2FC)
  integ$RNA_log2FC <- to_num(integ$RNA_log2FC)
  integ$ATAC_padj <- to_num(integ$ATAC_padj)
  integ$RNA_padj <- to_num(integ$RNA_padj)
  integ$label <- as.character(integ$Gene)
  integ$annotation_short <- ifelse(grepl("promoter|TSS|UTR|exon", integ$ATAC_annotation, ignore.case = TRUE), "proximal/exonic", ifelse(grepl("intron", integ$ATAC_annotation, ignore.case = TRUE), "intronic", "intergenic"))

  p_quad <- ggplot(integ, aes(ATAC_log2FC, RNA_log2FC, color = Regulatory_State, shape = annotation_short, label = label)) +
    geom_hline(yintercept = 0, color = "grey65", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey65", linewidth = 0.3) +
    geom_point(size = 2.8, alpha = 0.9) +
    geom_text_repel(size = 3, max.overlaps = Inf, show.legend = FALSE) +
    facet_wrap(~ Contrast, nrow = 1) +
    scale_color_manual(values = c("Activated" = "#b2182b", "Repressed" = "#2166ac", "Stable" = "grey45", "Primed (open, not expressed)" = "#d95f02"), na.value = "grey50") +
    labs(
      title = "18 genes in the supplied RNA/ATAC quadrant tables",
      subtitle = "Linked ATAC peak may be promoter, intronic, intergenic, or exonic",
      x = "Linked ATAC log2FC",
      y = "RNA log2FC",
      color = "Regulatory state",
      shape = "ATAC annotation"
    ) +
    theme_pg()

  integ_heat <- do.call(rbind, lapply(c("ATAC_log2FC", "RNA_log2FC"), function(metric) {
    data.frame(
      Gene = integ$Gene,
      Contrast = integ$Contrast,
      Metric = ifelse(metric == "ATAC_log2FC", "Linked ATAC", "RNA"),
      logFC = integ[[metric]],
      state = integ$Regulatory_State,
      stringsAsFactors = FALSE
    )
  }))
  integ_heat$Gene <- factor(integ_heat$Gene, levels = rev(target_order))
  integ_heat$ContrastMetric <- factor(paste(integ_heat$Contrast, integ_heat$Metric, sep = "\n"), levels = c("KO_vs_WT\nLinked ATAC", "KO_vs_WT\nRNA", "NLS_vs_WT\nLinked ATAC", "NLS_vs_WT\nRNA"))

  p_integ_heat <- ggplot(integ_heat, aes(ContrastMetric, Gene, fill = pmax(pmin(logFC, 3), -3))) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, na.value = "grey90", name = "log2FC\n(capped)") +
    labs(
      title = "Linked ATAC and RNA in target genes",
      subtitle = "Values from supplied quadrant spreadsheets",
      x = NULL,
      y = NULL
    ) +
    theme_pg() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  fig_quadrant <- p_quad / p_integ_heat + plot_layout(heights = c(1, 1.15)) + plot_annotation(tag_levels = "A")
  save_plot(fig_quadrant, "figure_3_target_genes_quadrant_context", width = 14, height = 11)
}

# -----------------------------------------------------------------------------
# Figure 4: 18-gene promoter motif occurrence context
# -----------------------------------------------------------------------------

prom_motifs <- read.delim("results/promoter_enrichment/target_promoter_tfbs_family_by_gene.tsv", stringsAsFactors = FALSE, check.names = FALSE)
prom_motifs <- prom_motifs[prom_motifs$family %in% family_levels & prom_motifs$gene %in% target_order, ]
prom_motifs <- merge(prom_motifs, program_map, by = "family", all.x = TRUE)
prom_motifs$gene <- factor(prom_motifs$gene, levels = rev(target_order))
prom_motifs$family <- factor(prom_motifs$family, levels = family_levels)
prom_motifs$motif_hits_capped <- pmin(prom_motifs$motif_hits, 25)

p_prom <- ggplot(prom_motifs, aes(family, gene, fill = motif_hits_capped)) +
  geom_tile(color = "white", linewidth = 0.45) +
  facet_grid(. ~ program, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b", name = "Promoter\nmotif hits\n(capped)") +
  labs(
    title = "18-gene promoter motif context",
    subtitle = "Descriptive promoter-proximal motif occurrence in TSS -1 kb/+100 bp",
    x = NULL,
    y = NULL
  ) +
  theme_pg() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot(p_prom, "figure_4_target_gene_promoter_motif_context", width = 11, height = 7)

# -----------------------------------------------------------------------------
# Write compact summary table used for interpretation.
# -----------------------------------------------------------------------------

gene_summary <- merge(
  rna_long[rna_long$contrast %in% c("KO_vs_WT", "NLS_vs_WT"), ],
  atac_long[atac_long$contrast %in% c("KO_vs_WT", "NLS_vs_WT"), c("gene", "contrast", "logFC", "fdr", "n_promoter_peaks")],
  by = c("gene", "contrast"),
  suffixes = c("_rna", "_promoter_atac"),
  all = TRUE
)
gene_summary <- gene_summary[order(match(as.character(gene_summary$gene), target_order), gene_summary$contrast), ]
write.table(gene_summary, file.path(outdir, "target_gene_rna_promoter_atac_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message("Wrote comprehensive summary figures to ", normalizePath(outdir))
