suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

out_dir <- Sys.getenv("PAL_PCA_FIGURE_DIR", unset = file.path(getwd(), "figures"))
root <- Sys.getenv("PAL_PCA_PIPELINE_ROOT", unset = file.path(getwd(), "pipeline_outputs"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

theme_paper <- theme_minimal(base_size = 11, base_family = "Arial") +
  theme(
    plot.title = element_text(face = "bold", size = 12, colour = "#1F2937"),
    plot.subtitle = element_text(size = 9.5, colour = "#4B5563"),
    axis.title = element_text(face = "bold", colour = "#374151"),
    axis.text = element_text(colour = "#374151"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(8, 12, 8, 8)
  )

# Figure 1: evidence-layer design. This is not an old-versus-new comparison.
nodes <- data.frame(
  x = c(1, 1, 1, 3, 3, 5, 5, 7),
  y = c(1.5, 2.55, 0.45, 2.2, 0.8, 2.2, 0.8, 1.5),
  label = c(
    "PAL/PCA target evidence\nChEMBL, BindingDB, Swiss, SEA",
    "Disease-context genes\nEFO, GWAS Catalog, Open Targets, QuickGO",
    "Brain-vascular omics\nretained cell-layer genes",
    "Disease layer\n178 drug targets ∩ 3,505 disease genes",
    "Refined brain-vascular layer\ndrug targets ∩ retained omics genes",
    "Disease-layer prioritization\n73 genes",
    "Brain-vascular prioritization\n35 genes",
    "Network and pathway integration\nPPI, WGCNA, enrichment, direction"
  ),
  fill = c("#DCEAF7", "#F4E1D2", "#E2F0D9", "#BFD7EA", "#D9EAD3", "#8FB9D6", "#9BCB8C", "#E8D6A8")
)
arrows <- data.frame(
  x = c(1.75, 1.75, 1.75, 1.75, 3.75, 3.75, 5.75, 5.75),
  xend = c(2.25, 2.25, 2.25, 2.25, 4.25, 4.25, 6.25, 6.25),
  y = c(2.55, 1.5, 1.5, 0.45, 2.2, 0.8, 2.2, 0.8),
  yend = c(2.2, 2.2, 0.8, 0.8, 2.2, 0.8, 1.5, 1.5)
)
p1 <- ggplot() +
  geom_segment(data = arrows, aes(x, y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.6,
               colour = "#536273") +
  geom_label(data = nodes, aes(x, y, label = label, fill = fill),
             size = 3.1, label.size = 0.35, label.r = unit(0.15, "lines"),
             lineheight = 1.05, colour = "#1F2937") +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0.1, 7.9), ylim = c(0.25, 2.75), clip = "off") +
  labs(title = "Layer-separated computational study design",
       subtitle = "Disease-context and brain-vascular omics evidence were analyzed as distinct biological layers") +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "#4B5563"),
        plot.margin = margin(10, 20, 10, 20))
ggsave(file.path(out_dir, "Figure_1_study_design.png"), p1, width = 11, height = 4.2, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Figure_1_study_design.pdf"), p1, width = 11, height = 4.2, bg = "white", device = cairo_pdf)

# Figure 2: principal mechanism axes. The duplicated disease PI3K communities
# are consolidated as one functional family and are not counted as replication.
axis_summary <- read.csv(file.path(root, "07_pathway_analysis/04_outputs/mechanism_axis/mechanism_axis_summary.csv"),
                         check.names = FALSE)
axis_membership <- read.csv(file.path(root, "07_pathway_analysis/04_outputs/mechanism_axis/mechanism_axis_term_membership.csv"),
                            check.names = FALSE)
disease_pi3k_ids <- c("disease_layer_disease_phenotype__AX001", "disease_layer_disease_phenotype__AX002")
disease_pi3k_terms <- subset(axis_membership, axis_id %in% disease_pi3k_ids)
disease_pi3k_genes <- unique(trimws(unlist(strsplit(paste(disease_pi3k_terms$hit_genes, collapse = ";"), ";", fixed = TRUE))))
disease_pi3k_genes <- disease_pi3k_genes[nzchar(disease_pi3k_genes)]
disease_pi3k_strength <- -log10(min(disease_pi3k_terms$p_value, na.rm = TRUE)) *
  log2(1 + nrow(disease_pi3k_terms)) * log2(1 + length(disease_pi3k_genes))
brain_axes <- subset(axis_summary, analysis_unit == "cell_layer:brain_endothelial")
disease_nr <- subset(axis_summary, axis_id == "disease_layer_disease_phenotype__AX003")
axes <- rbind(
  data.frame(layer = "Disease", axis = "PI3K-Akt / growth signaling family",
             strength = disease_pi3k_strength, genes = length(disease_pi3k_genes)),
  data.frame(layer = "Disease", axis = "Nuclear receptor / estrogen-related",
             strength = disease_nr$axis_strength_score, genes = disease_nr$hit_gene_count),
  data.frame(layer = "Brain endothelial", axis = brain_axes$axis_label,
             strength = brain_axes$axis_strength_score, genes = brain_axes$hit_gene_count)
)
axes$label <- paste(axes$layer, axes$axis, sep = " | ")
axes$label <- factor(axes$label, levels = rev(axes$label))
p2 <- ggplot(axes, aes(strength, label, size = genes, colour = layer)) +
  geom_segment(aes(x = 0, xend = strength, yend = label), linewidth = 0.65, colour = "#D1D5DB") +
  geom_point(alpha = 0.92) +
  scale_colour_manual(values = c("Disease" = "#C15B3A", "Brain endothelial" = "#2F75B5")) +
  scale_size_continuous(range = c(4, 10), breaks = c(5, 10, 20, 28)) +
  labs(title = "Mechanism axes prioritized from the current analysis",
       subtitle = "Independent layers converge on PI3K-Akt/growth signaling;\namyloid-beta response is endothelial-contextual",
       x = "Axis strength score", y = NULL, colour = "Layer", size = "Hit genes") +
  theme_paper
ggsave(file.path(out_dir, "Figure_5_mechanism_axes.png"), p2, width = 10.5, height = 5.4, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Figure_5_mechanism_axes.pdf"), p2, width = 10.5, height = 5.4, bg = "white", device = cairo_pdf)

# Figure 3: multi-evidence profile for the leading brain-endothelial candidates.
ranked <- read.csv(file.path(root, "09_prioritization/04_outputs/gene_level_multi_evidence_rank.csv"),
                   check.names = FALSE)
evidence_source <- subset(ranked, analysis_unit == "cell_layer:brain_endothelial" & rank_within_analysis_unit <= 10)
evidence_source <- evidence_source[order(evidence_source$rank_within_analysis_unit), ]
evidence <- data.frame(
  gene = evidence_source$gene,
  score = evidence_source$multi_evidence_rank_score,
  abs_log2fc = evidence_source$best_omics_abs_log2FC,
  neglog10_fdr = -log10(evidence_source$best_omics_padj),
  ppi_degree = evidence_source$ppi_degree,
  abs_kme = evidence_source$best_abs_kME,
  pathway_hits = evidence_source$pathway_formal_hit_count,
  dual_compound = as.integer(grepl("PAL", evidence_source$`Compound support`, fixed = TRUE) &
                             grepl("PCA", evidence_source$`Compound support`, fixed = TRUE))
)
scale01 <- function(x) if (diff(range(x)) == 0) rep(0.5, length(x)) else rescale(x)
mat <- data.frame(
  gene = evidence$gene,
  `Overall rank score` = scale01(evidence$score),
  `Disease-model |log2FC|` = scale01(evidence$abs_log2fc),
  `DE confidence (−log₁₀ FDR)` = scale01(evidence$neglog10_fdr),
  `PPI degree` = scale01(evidence$ppi_degree),
  `WGCNA |kME|` = scale01(evidence$abs_kme),
  `Pathway-term support` = scale01(evidence$pathway_hits),
  `PAL + PCA support` = evidence$dual_compound,
  check.names = FALSE
)
long <- reshape(mat, varying = names(mat)[-1], v.names = "value", timevar = "evidence",
                times = names(mat)[-1], direction = "long")
long$gene <- factor(long$gene, levels = rev(evidence$gene))
long$evidence <- factor(long$evidence, levels = names(mat)[-1])
p3 <- ggplot(long, aes(evidence, gene, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.55) +
  scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#3182BD", "#08306B"), limits = c(0,1)) +
  labs(title = "Evidence profile of leading brain-endothelial candidates",
       subtitle = "Values are column-scaled for visualization and must not be compared across evidence types",
       x = NULL, y = NULL, fill = "Scaled\nevidence") +
  theme_paper +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "right")
ggsave(file.path(out_dir, "Figure_3_core_evidence_heatmap.png"), p3, width = 10.5, height = 5.7, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Figure_3_core_evidence_heatmap.pdf"), p3, width = 10.5, height = 5.7, bg = "white", device = cairo_pdf)
