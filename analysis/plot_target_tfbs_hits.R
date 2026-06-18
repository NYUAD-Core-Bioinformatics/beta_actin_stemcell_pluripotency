suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[[1]] else "results/promoter_enrichment"
prefix <- if (length(args) >= 2) args[[2]] else "target_promoter_tfbs_occurrence"
threshold_label <- if (length(args) >= 3) args[[3]] else "0.90"

target_info <- read.delim(
  file.path(outdir, "target_promoters_1000up_100down_protein_coding.tsv"),
  sep = "\t",
  stringsAsFactors = FALSE
)
family_gene <- read.delim(
  file.path(outdir, "target_promoter_tfbs_family_by_gene.tsv"),
  sep = "\t",
  stringsAsFactors = FALSE
)
family_summary <- read.delim(
  file.path(outdir, "target_promoter_tfbs_family_summary.tsv"),
  sep = "\t",
  stringsAsFactors = FALSE
)

target_info$gene_group <- factor(
  target_info$gene_group,
  levels = c("ECM_niche", "pluripotency_lineage_TF", "mechanosensing_adhesion"),
  labels = c("ECM / niche", "Pluripotency / lineage TFs", "Mechanosensing / adhesion")
)

gene_levels <- target_info$gene_name
family_levels <- family_summary$family

family_gene <- merge(
  family_gene,
  target_info[, c("gene_name", "gene_group")],
  by.x = "gene",
  by.y = "gene_name",
  all.x = TRUE,
  sort = FALSE
)
family_gene$gene <- factor(family_gene$gene, levels = gene_levels)
family_gene$family <- factor(family_gene$family, levels = rev(family_levels))
family_gene$hit_label <- ifelse(family_gene$motif_hits > 0, family_gene$motif_hits, "")
family_gene$hit_label_color <- ifelse(family_gene$motif_hits >= 8, "white", "black")

family_summary$family <- factor(family_summary$family, levels = family_levels)

heat <- ggplot(family_gene, aes(gene, family)) +
  geom_tile(aes(fill = motif_hits), color = "white", linewidth = 0.45) +
  geom_text(aes(label = hit_label, color = hit_label_color), size = 2.55, fontface = "bold", show.legend = FALSE) +
  facet_grid(. ~ gene_group, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#EFF3F6", high = "#2E6F87", name = "Motif hits") +
  scale_color_identity() +
  labs(
    title = "A priori TFBS motif families in the 18 target promoters",
    subtitle = paste0("Descriptive promoter-proximal motif occurrence: TSS -1000/+100 bp, JASPAR 2024 vertebrate motifs, relative PWM threshold ", threshold_label, ". Cell numbers report motif-hit counts; blank cells are 0."),
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.background = element_rect(fill = "grey92", color = NA),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

bar <- ggplot(family_summary, aes(genes_with_any_hit, family)) +
  geom_col(fill = "#6B8E67", width = 0.72) +
  geom_text(aes(label = paste0(genes_with_any_hit, "/", genes_total)), hjust = -0.08, size = 3.2) +
  scale_y_discrete(limits = rev(family_levels)) +
  scale_x_continuous(limits = c(0, max(family_summary$genes_total) + 2), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Family coverage",
    x = "Target promoters with >=1 hit",
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

combined <- heat / bar + plot_layout(heights = c(2.2, 1))

ggsave(file.path(outdir, paste0(prefix, ".png")), combined, width = 13, height = 9.5, dpi = 320)
ggsave(file.path(outdir, paste0(prefix, ".pdf")), combined, width = 13, height = 9.5)

message("Wrote ", file.path(outdir, paste0(prefix, ".png")))
