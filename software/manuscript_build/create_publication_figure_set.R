suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(igraph)
  library(ggraph)
  library(ggrepel)
})

root <- Sys.getenv("PAL_PCA_PIPELINE_ROOT", unset = file.path(getwd(), "pipeline_outputs"))
out_dir <- Sys.getenv("PAL_PCA_FIGURE_DIR", unset = file.path(getwd(), "figures"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal <- c(blue = "#0072B2", orange = "#E69F00", green = "#009E73",
         vermillion = "#D55E00", purple = "#CC79A7", sky = "#56B4E9",
         yellow = "#F0E442", grey = "#7A7A7A", light = "#E8EEF3")

theme_paper <- theme_minimal(base_size = 9.5, base_family = "Arial") +
  theme(plot.title = element_text(face = "bold", size = 11, colour = "#1F2937"),
        plot.subtitle = element_text(size = 8.5, colour = "#4B5563"),
        axis.title = element_text(face = "bold", colour = "#374151"),
        axis.text = element_text(colour = "#374151"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "bottom", plot.margin = margin(6, 8, 6, 6))

save_plot <- function(p, stem, width = 6.9, height = 5.2) {
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = width, height = height,
         dpi = 600, units = "in", bg = "white")
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = width, height = height,
         units = "in", bg = "white", device = cairo_pdf)
}

targets <- read_csv(file.path(root, "03_target_prediction/04_outputs/no_bias_retained_targets.csv"), show_col_types = FALSE)
disease <- read_csv(file.path(root, "05_intersection/04_outputs/broad_disease_intersection.csv"), show_col_types = FALSE)
cell <- read_csv(file.path(root, "05_intersection/04_outputs/refined_structure_cell_intersection.csv"), show_col_types = FALSE)
ranked <- read_csv(file.path(root, "09_prioritization/04_outputs/gene_level_multi_evidence_rank.csv"), show_col_types = FALSE)

# Figure 2: target evidence, exact set partition, and cell-context counts.
evidence_counts <- targets %>%
  mutate(Evidence = if_else(grepl("experimental", Evidence_strength, ignore.case = TRUE),
                            "Experimental activity", "Prediction support")) %>%
  count(Compound, Evidence)
p2a <- ggplot(evidence_counts, aes(Compound, n, fill = Evidence)) +
  geom_col(width = .68) + geom_text(aes(label = n), position = position_stack(vjust = .5),
                                    colour = "white", fontface = "bold", size = 3) +
  scale_fill_manual(values = c("Experimental activity" = pal[["vermillion"]],
                               "Prediction support" = pal[["blue"]])) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(title = "Retained target rows", y = "Rows", x = NULL, fill = NULL) + theme_paper +
  theme(legend.text = element_text(size = 7), legend.key.height = unit(0.3, "cm"))

dgenes <- unique(disease[["Gene symbol"]]); cgenes <- unique(cell[["Gene symbol"]])
partition <- tibble(Category = factor(c("Neither retained layer", "Disease only", "Shared", "Brain-vascular only"),
                                      levels = c("Neither retained layer", "Disease only", "Shared", "Brain-vascular only")),
                    n = c(91, length(setdiff(dgenes, cgenes)), length(intersect(dgenes, cgenes)),
                          length(setdiff(cgenes, dgenes))))
p2b <- ggplot(partition, aes(x = "178 unique targets", y = n, fill = Category)) +
  geom_col(width = .58) + geom_text(aes(label = n), position = position_stack(vjust = .5),
                                    colour = "white", fontface = "bold", size = 3) +
  scale_fill_manual(values = c("Neither retained layer" = "#9CA3AF", "Disease only" = pal[["orange"]],
                               "Shared" = pal[["green"]], "Brain-vascular only" = pal[["purple"]])) +
  guides(fill = guide_legend(ncol = 2)) +
  labs(title = "Exact target-layer partition", subtitle = "Disease 73; brain-vascular 35; overlap 21",
       y = "Unique genes", x = NULL, fill = NULL) + theme_paper +
  theme(legend.text = element_text(size = 7), legend.key.height = unit(0.3, "cm"))

ctx <- cell %>% count(cell_layer, name = "Rows") %>%
  mutate(Context = recode(cell_layer, brain_endothelial = "Broad endothelial",
                          brain_endothelial_capillary = "Capillary endothelial",
                          brain_endothelial_venous = "Venous endothelial", brain_pericyte = "Pericyte"),
         Context = reorder(Context, Rows))
p2c <- ggplot(ctx, aes(Rows, Context)) +
  geom_segment(aes(x = 0, xend = Rows, yend = Context), colour = "#B8C4CE", linewidth = .8) +
  geom_point(size = 3.8, colour = pal[["blue"]]) + geom_text(aes(label = Rows), hjust = -.55, size = 3) +
  scale_x_continuous(limits = c(0, 39), expand = expansion(mult = c(0, .03))) +
  labs(title = "Cell-context counts", subtitle = "36 rows / 35 unique genes",
       x = "Rows", y = NULL) + theme_paper

fig2 <- (p2a | p2b | p2c) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12), plot.title = element_text(size = 9.2))
save_plot(fig2, "Figure_2_target_layers", height = 4.2)

# Figure 4: exact high-confidence STRING functional-association networks.
read_network <- function(prefix) {
  e <- read_tsv(file.path(root, "06_network/04_outputs/formal_string_ppi", paste0(prefix, "_edges.tsv")), show_col_types = FALSE)
  n <- read_csv(file.path(root, "06_network/04_outputs/formal_string_ppi", paste0(prefix, "_nodes.csv")), show_col_types = FALSE)
  list(e = e, n = n)
}
dn <- read_network("disease_layer__disease_phenotype_string")
cn <- read_network("cell_layer__brain_endothelial_string")
priority_d <- ranked %>% filter(analysis_unit == "disease_layer:disease_phenotype", rank_within_analysis_unit <= 10) %>% pull(gene)
priority_c <- ranked %>% filter(analysis_unit == "cell_layer:brain_endothelial", rank_within_analysis_unit <= 10) %>% pull(gene)

network_plot <- function(net, priority, title, seed) {
  g <- graph_from_data_frame(net$e %>% select(source, target, score), directed = FALSE,
                             vertices = net$n %>% rename(name = `Gene symbol`))
  g <- induced_subgraph(g, vids = V(g)[degree(g) > 0])
  set.seed(seed)
  V(g)$priority <- ifelse(V(g)$name %in% priority, "Top-ranked candidate", "Other input gene")
  top_hubs <- names(sort(degree(g), decreasing = TRUE))[seq_len(min(4, vcount(g)))]
  V(g)$label <- ifelse(V(g)$name %in% priority | V(g)$name %in% top_hubs, V(g)$name, "")
  ggraph(g, layout = "stress") +
    geom_edge_link(aes(width = score, alpha = score), colour = "#8696A5", show.legend = FALSE) +
    geom_node_point(aes(size = degree, colour = priority), alpha = .95) +
    geom_node_text(aes(label = label), repel = TRUE, size = 2.5, family = "Arial") +
    scale_colour_manual(values = c("Top-ranked candidate" = pal[["vermillion"]], "Other input gene" = pal[["blue"]])) +
    scale_size_continuous(range = c(2.0, 7.0), limits = c(1, 16), breaks = c(1, 4, 8, 16)) +
    scale_edge_width(range = c(.25, 1.2)) + scale_edge_alpha(range = c(.25, .75)) +
    labs(title = title, colour = NULL, size = "Degree") + theme_graph(base_family = "Arial") +
    theme(plot.title = element_text(face = "bold", size = 10), legend.position = "bottom")
}
dn_connected <- sum(dn$n$degree > 0); cn_connected <- sum(cn$n$degree > 0)
fig4 <- network_plot(dn, priority_d, sprintf("Disease layer\n%d input / %d connected / %d edges", nrow(dn$n), dn_connected, nrow(dn$e)), 20260714) |
  network_plot(cn, priority_c, sprintf("Brain-endothelial layer\n%d input / %d connected / %d edges", nrow(cn$n), cn_connected, nrow(cn$e)), 20260715)
fig4 <- fig4 + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12), legend.position = "bottom")
save_plot(fig4, "Figure_4_layered_ppi", height = 4.6)

# Figure 6: BMEC PCA, differential expression, module-trait association, and candidate support.
pca <- read_csv(file.path(root, "04_disease_context/04_outputs/processed_omics_rebuild/pca_qc/GSE216004_bulk_BMEC_aging_pca_coordinates.csv"), show_col_types = FALSE)
pvar <- read_csv(file.path(root, "04_disease_context/04_outputs/processed_omics_rebuild/pca_qc/GSE216004_bulk_BMEC_aging_pca_variance.csv"), show_col_types = FALSE)
de <- read_csv(file.path(root, "04_disease_context/04_outputs/processed_omics/standardized_omics_results.csv"), show_col_types = FALSE) %>%
  filter(dataset_id == "GSE216004_bulk_BMEC_aging")
mods <- read_csv(file.path(root, "06_network/04_outputs/wgcna/wgcna_module_trait_correlations.csv"), show_col_types = FALSE) %>%
  filter(dataset_id == "GSE216004_bulk_BMEC_aging")
pc1 <- 100 * pvar$variance_fraction[pvar$component == "PC1"]
pc2 <- 100 * pvar$variance_fraction[pvar$component == "PC2"]
pca <- pca %>% mutate(Group = recode(group, control = "Young (2 months)", model = "Aged (24 months)"))
p6a <- ggplot(pca, aes(PC1, PC2, colour = Group, label = sample_id)) +
  stat_ellipse(type = "norm", level = .68, linewidth = .55, show.legend = FALSE) +
  geom_point(size = 2.8) + geom_text_repel(size = 2.1, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = c("Young (2 months)" = pal[["blue"]], "Aged (24 months)" = pal[["vermillion"]])) +
  labs(title = "BMEC sample structure", x = sprintf("PC1 (%.1f%%)", pc1), y = sprintf("PC2 (%.1f%%)", pc2), colour = NULL) + theme_paper

core <- c("GSK3B","EP300","PTGS2","ACHE","MMP9","IGF1R","DYRK1A","ADRB2","PIK3CD","ADRB1")
de <- de %>% mutate(Significance = case_when(padj <= .05 & log2FC >= .25 ~ "Up",
                                              padj <= .05 & log2FC <= -.25 ~ "Down", TRUE ~ "Not retained"),
                    core_label = if_else(gene %in% core, gene, NA_character_), neglog = -log10(pmax(padj, 1e-300)))
p6b <- ggplot(filter(de, is.finite(log2FC), is.finite(neglog)), aes(log2FC, neglog, colour = Significance)) +
  geom_point(size = .7, alpha = .45) + geom_vline(xintercept = c(-.25,.25), linetype = 2, colour = "#777777") +
  geom_hline(yintercept = -log10(.05), linetype = 2, colour = "#777777") +
  geom_point(data = filter(de, gene %in% core, is.finite(log2FC), is.finite(neglog)), size = 1.8, shape = 21, fill = "white", stroke = .7) +
  geom_text_repel(data = filter(de, gene %in% core, is.finite(log2FC), is.finite(neglog)), aes(label = gene),
                  size = 2.0, max.overlaps = Inf, box.padding = .2) +
  scale_colour_manual(values = c("Down" = pal[["blue"]], "Not retained" = "#B8B8B8", "Up" = pal[["vermillion"]])) +
  labs(title = "Aging BMEC differential expression", x = "log2 fold change", y = expression(-log[10](adjusted~P)), colour = NULL) + theme_paper

mods_top <- mods %>% arrange(desc(abs(module_trait_cor))) %>% slice_head(n = 12) %>%
  mutate(label = paste0(module, " (n=", module_gene_count, ")"), label = reorder(label, module_trait_cor),
         Assoc = if_else(trait_associated, "FDR-significant", "Not significant"))
p6c <- ggplot(mods_top, aes(module_trait_cor, label, colour = Assoc)) +
  geom_vline(xintercept = 0, colour = "#9CA3AF") + geom_segment(aes(x = 0, xend = module_trait_cor, yend = label), colour = "#CBD5E1") +
  geom_point(size = 3.0) + scale_colour_manual(values = c("FDR-significant" = pal[["vermillion"]], "Not significant" = pal[["grey"]])) +
  labs(title = "WGCNA module-trait associations", subtitle = "Orange denotes FDR-significant M001",
       x = "Correlation with aged-vs-young trait", y = NULL, colour = NULL) + theme_paper +
  theme(legend.position = "none")

core_de <- ranked %>% filter(analysis_unit == "cell_layer:brain_endothelial", gene %in% core) %>%
  transmute(gene, log2FC = if_else(direction == "down_in_disease_model", -best_omics_abs_log2FC, best_omics_abs_log2FC),
            padj = best_omics_padj, kME = best_abs_kME) %>% mutate(gene = reorder(gene, log2FC))
p6d <- ggplot(core_de, aes(log2FC, gene, size = abs(kME), colour = -log10(padj))) +
  geom_vline(xintercept = 0, colour = "#9CA3AF", show.legend = FALSE) +
  geom_segment(aes(x = 0, xend = log2FC, yend = gene), colour = "#CBD5E1", show.legend = FALSE) +
  geom_point(show.legend = TRUE) +
  scale_colour_viridis_c(option = "C", direction = -1,
                         guide = guide_colourbar(title.position = "top", barheight = unit(1.4, "cm"), barwidth = unit(0.24, "cm"))) +
  scale_size_continuous(range = c(3.0, 6.0), limits = c(0.84, 0.95), breaks = c(0.85, 0.90, 0.95),
                        guide = guide_legend(title.position = "top", override.aes = list(colour = "#4B5563"))) +
  labs(title = "Leading candidates in BMEC data", x = "Aged-vs-young log2 fold change", y = NULL,
       colour = "−log₁₀(FDR)", size = "|kME|") + theme_paper +
  theme(legend.position = "right", legend.box = "vertical", legend.title = element_text(size = 7.5, face = "bold"),
        legend.text = element_text(size = 7), legend.spacing.y = unit(0.12, "cm"), legend.margin = margin(0, 0, 0, 3))

fig6 <- (p6a | p6b) / (p6c | p6d) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 12))
save_plot(fig6, "Figure_6_bmec_wgcna", height = 7.2)

# Supplementary Figure S1: evidence provenance.
src <- targets %>% separate_rows(Sources, sep = ";\\s*") %>%
  mutate(Evidence = case_when(Sources %in% c("ChEMBL", "BindingDB") ~ "Experimental activity",
                              Sources %in% c("SwissTargetPrediction", "SEA") ~ "Prediction support",
                              TRUE ~ "Other")) %>%
  count(Compound, Sources, Evidence) %>% mutate(Sources = reorder(Sources, n))
s1 <- ggplot(src, aes(n, Sources, fill = Evidence)) + geom_col() + facet_wrap(~Compound, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = c("Experimental activity" = pal[["vermillion"]], "Prediction support" = pal[["blue"]])) +
  labs(title = "Compound-target evidence provenance", x = "Retained source-specific records", y = NULL, fill = NULL) + theme_paper
save_plot(s1, "Supplementary_Figure_S1_target_provenance", height = 4.2)

# Supplementary Figure S2: hub stability across the two exact STRING networks.
hubs <- read_csv(file.path(root, "06_network/04_outputs/formal_string_ppi_hub_stability.csv"), show_col_types = FALSE) %>%
  filter(analysis_unit %in% c("disease_layer:disease_phenotype", "cell_layer:brain_endothelial")) %>%
  group_by(analysis_unit) %>% arrange(desc(hub_consensus_fraction), desc(degree), .by_group = TRUE) %>% slice_head(n = 15) %>% ungroup() %>%
  mutate(layer = recode(analysis_unit, `disease_layer:disease_phenotype` = "Disease", `cell_layer:brain_endothelial` = "Brain endothelial"),
         label = paste(layer, `Gene symbol`, sep = " | "), label = reorder(label, degree))
s2 <- ggplot(hubs, aes(degree, label, size = hub_consensus_fraction, colour = layer)) +
  geom_segment(aes(x = 0, xend = degree, yend = label), colour = "#CBD5E1", show.legend = FALSE) + geom_point() +
  scale_colour_manual(values = c("Disease" = pal[["orange"]], "Brain endothelial" = pal[["blue"]])) +
  scale_x_continuous(limits = c(0, 17), breaks = c(0, 5, 10, 15), expand = expansion(mult = c(0, .02))) +
  scale_size_continuous(range = c(2, 6), limits = c(0,1),
                        guide = guide_legend(title.position = "top", override.aes = list(colour = "#4B5563"))) +
  labs(title = "STRING hub stability", x = "Degree", y = NULL, colour = "Layer", size = "Hub consensus") + theme_paper +
  theme(legend.position = "right", legend.box = "vertical", legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 7.5), legend.margin = margin(0, 0, 0, 4))
save_plot(s2, "Supplementary_Figure_S2_hub_stability", height = 6.4)

# Supplementary Figure S3: BMEC correlation QC and MA plot.
corr <- read_csv(file.path(root, "04_disease_context/04_outputs/processed_omics_rebuild/pca_qc/GSE216004_bulk_BMEC_aging_sample_correlation.csv"), show_col_types = FALSE)
if (all(c("sample_1","sample_2","correlation") %in% names(corr))) {
  corr_long <- corr
} else {
  corr_long <- corr %>% rename(sample_1 = 1) %>% pivot_longer(-sample_1, names_to = "sample_2", values_to = "correlation")
}
s3a <- ggplot(corr_long, aes(sample_1, sample_2, fill = correlation)) + geom_tile() +
  scale_fill_viridis_c(limits = c(min(corr_long$correlation, na.rm = TRUE),1)) +
  labs(title = "Sample correlation", x = NULL, y = NULL, fill = "Pearson r") + theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6), axis.text.y = element_text(size = 6))
mean_col <- intersect(c("baseMean","mean_expression","mean_normalized_count"), names(de))[1]
if (is.na(mean_col)) {
  s3b <- p6b + labs(title = "Differential-expression QC")
} else {
  s3b <- ggplot(de, aes(log10(.data[[mean_col]] + 1), log2FC, colour = Significance)) + geom_point(size=.7, alpha=.45) +
    geom_hline(yintercept = c(-.25,.25), linetype=2) + scale_colour_manual(values=c("Down"=pal[["blue"]],"Not retained"="#B8B8B8","Up"=pal[["vermillion"]])) +
    labs(title="MA-style diagnostic", x="log10 mean expression + 1", y="log2 fold change", colour=NULL) + theme_paper
}
s3 <- (s3a | s3b) + plot_annotation(tag_levels = "A")
save_plot(s3, "Supplementary_Figure_S3_bmec_qc", height = 3.7)

# Supplementary Figure S4: WGCNA power and full module-trait diagnostics.
pow <- read_csv(file.path(root, "06_network/04_outputs/wgcna/r_backend_work/GSE216004_bulk_BMEC_aging/power_fit.csv"), show_col_types = FALSE)
power_x <- intersect(c("Power","power","soft_power"), names(pow))[1]
fit_y <- intersect(c("SFT.R.sq","signed_R2","scale_free_fit","scale_free_r2","fit"), names(pow))[1]
s4a <- ggplot(pow, aes(.data[[power_x]], .data[[fit_y]])) + geom_line(colour=pal[["blue"]]) + geom_point(colour=pal[["blue"]]) +
  geom_vline(xintercept=4, linetype=2, colour=pal[["vermillion"]]) + labs(title="Soft-threshold diagnostics", x="Power", y="Scale-free topology fit") + theme_paper
s4mods <- mods %>% arrange(module_trait_cor) %>% mutate(module_index=row_number(), Highlight=if_else(module=="M001","M001","Other modules"))
s4b <- ggplot(s4mods, aes(module_trait_cor,module_index,colour=Highlight)) +
  geom_vline(xintercept=0,colour="#9CA3AF") + geom_point(aes(size=module_gene_count),alpha=.75) +
  geom_text_repel(data=filter(s4mods,module=="M001"),aes(label=paste0(module," (r = ",round(module_trait_cor,3),")")),size=2.6,show.legend=FALSE) +
  scale_colour_manual(values=c("M001"=pal[["vermillion"]],"Other modules"=pal[["grey"]])) +
  labs(title="All BMEC modules",x="Trait correlation",y="Module index (sorted by r)",colour=NULL,size="Genes") + theme_paper +
  guides(colour="none")
s4 <- (s4a | s4b) + plot_annotation(tag_levels = "A")
save_plot(s4, "Supplementary_Figure_S4_wgcna_diagnostics", height = 4.2)

# Supplementary Figure S5: explicitly nonconfirmatory directional support.
sig_scores <- read_csv(file.path(root, "06_network/04_outputs/cell_state_signature/cell_state_sample_signature_scores.csv"), show_col_types = FALSE) %>%
  mutate(Group = recode(condition, Control = "Control", AD = "Alzheimer disease"))
sig_cmp <- read_csv(file.path(root, "06_network/04_outputs/cell_state_signature/ucell_celltype_disease_comparison.csv"), show_col_types = FALSE)
prog <- read_csv(file.path(root, "06_network/04_outputs/regulatory_pathway_activity/progeny_pathway_activity.csv"), show_col_types = FALSE) %>%
  mutate(pathway = reorder(pathway, progeny_delta_disease_vs_control), Highlight = if_else(pathway == "PI3K", "PI3K", "Other pathways"))
s5a <- ggplot(sig_scores, aes(Group, signature_score_mean, colour=Group)) + geom_boxplot(outlier.shape=NA,width=.55) + geom_jitter(width=.08,size=1.8) +
  scale_colour_manual(values=c("Control"=pal[["blue"]],"Alzheimer disease"=pal[["vermillion"]])) +
  labs(title="Directional target signature",subtitle=sprintf("FDR = %.3f",sig_cmp$ucell_fdr[1]),x=NULL,y="Sample signature score",colour=NULL) + theme_paper +
  theme(legend.position="none")
s5b <- ggplot(prog,aes(progeny_delta_disease_vs_control,pathway,colour=Highlight)) + geom_vline(xintercept=0,colour="#9CA3AF") +
  geom_segment(aes(x=0,xend=progeny_delta_disease_vs_control,yend=pathway),colour="#CBD5E1",show.legend=FALSE) + geom_point(aes(size=-log10(progeny_fdr))) +
  scale_colour_manual(values=c("PI3K"=pal[["vermillion"]],"Other pathways"=pal[["grey"]])) +
  scale_size_continuous(guide=guide_legend(title.position="top",override.aes=list(colour="#4B5563"))) +
  labs(title="PROGENy activity differences",subtitle="No pathway passed FDR significance",x="Disease-versus-control score difference",y=NULL,
       colour="Pathway",size="−log₁₀(FDR)") + theme_paper +
  theme(legend.position="right",legend.box="vertical",legend.title=element_text(size=8,face="bold"),
        legend.text=element_text(size=7.5),legend.margin=margin(0,0,0,4))
s5 <- (s5a / s5b) + plot_layout(heights=c(.75,1.25)) + plot_annotation(tag_levels="A")
save_plot(s5,"Supplementary_Figure_S5_directional_support",height=7.8)

# Supplementary Figure S6: representative high-confidence enrichment terms.
terms <- read_csv(file.path(root,"07_pathway_analysis/04_outputs/formal_enrichment/layered_formal_pathway_priority_terms.csv"),show_col_types=FALSE) %>%
  filter(formal_priority_term) %>% group_by(analysis_unit) %>% arrange(p_value,.by_group=TRUE) %>% distinct(term_name,.keep_all=TRUE) %>% slice_head(n=12) %>% ungroup() %>%
  mutate(layer=recode(analysis_unit,`disease_layer:disease_phenotype`="Disease",`cell_layer:brain_endothelial`="Brain endothelial",.default=analysis_unit),
         label=paste(layer,term_name,sep=" | "),label=reorder(label,-log10(p_value)))
s6 <- ggplot(terms,aes(-log10(p_value),label,size=intersection_size,colour=layer)) + geom_point() +
  scale_colour_manual(values=c("Disease"=pal[["orange"]],"Brain endothelial"=pal[["blue"]])) +
  labs(title="Representative enrichment terms",x=expression(-log[10](P)),y=NULL,colour=NULL,size="Hit genes") + theme_paper
save_plot(s6,"Supplementary_Figure_S6_enrichment_terms",height=7.1)

# Machine-readable accuracy and traceability records.
audit <- tibble(metric=c("retained_target_rows","unique_target_genes","PAL_rows","PCA_rows","experimental_rows","prediction_rows",
                         "disease_intersection_genes","brain_vascular_intersection_genes","shared_genes","disease_only_genes","brain_only_genes",
                         "disease_ppi_nodes","disease_ppi_edges","endothelial_ppi_nodes","endothelial_ppi_edges","BMEC_samples","M001_genes","M001_r","M001_FDR"),
                value=c(nrow(targets),n_distinct(targets[["Target symbol"]]),sum(targets$Compound=="PAL"),sum(targets$Compound=="PCA"),
                        sum(grepl("experimental",targets$Evidence_strength,ignore.case=TRUE)),sum(grepl("prediction",targets$Evidence_strength,ignore.case=TRUE)),
                        length(dgenes),length(cgenes),length(intersect(dgenes,cgenes)),length(setdiff(dgenes,cgenes)),length(setdiff(cgenes,dgenes)),
                        nrow(dn$n),nrow(dn$e),nrow(cn$n),nrow(cn$e),nrow(pca),mods$module_gene_count[mods$module=="M001"],
                        mods$module_trait_cor[mods$module=="M001"],mods$module_trait_padj[mods$module=="M001"]))
write_csv(audit,file.path(out_dir,"figure_numeric_audit.csv"))

trace <- tibble(
  figure=c("Figure 2","Figure 4","Figure 6","Supplementary Figure S1","Supplementary Figure S2","Supplementary Figure S3","Supplementary Figure S4","Supplementary Figure S5","Supplementary Figure S6"),
  source=c("no_bias_retained_targets.csv; broad_disease_intersection.csv; refined_structure_cell_intersection.csv",
           "formal_string_ppi/*_edges.tsv and *_nodes.csv; gene_level_multi_evidence_rank.csv",
           "GSE216004 PCA coordinates/variance; standardized_omics_results.csv; WGCNA module outputs; gene-level rank",
           "no_bias_retained_targets.csv","formal_string_ppi_hub_stability.csv","GSE216004 sample_correlation.csv; standardized_omics_results.csv",
           "WGCNA power_fit.csv; wgcna_module_trait_correlations.csv","cell_state_sample_signature_scores.csv; ucell comparison; progeny_pathway_activity.csv",
           "layered_formal_pathway_priority_terms.csv"),
  transformation=c("Exact counts; evidence class from Evidence_strength; unique gene set arithmetic","STRING score >=700, add_nodes=0; stress layout; labels limited to top-ranked/high-degree nodes",
                   "PCA as supplied; DE thresholds FDR<=0.05 and |log2FC|>=0.25; top 12 modules by |r|; exact candidate metrics","Source-wise row counts",
                   "Top 15 per layer by consensus fraction then degree","Pearson sample correlation; MA diagnostic where mean-expression field is available","All supplied powers and modules; selected power marked at 4",
                   "Sample-level fallback signature; actual PROGENy output generated after stale status record","Top 12 unique formal terms per analysis unit by P value"),
  limitation=c("Rows are not unique genes; prediction is not binding evidence","Functional associations are not compound-target binding; layout geometry has no biological meaning",
               "Aging contrast is not PAL/PCA treatment; module correlation is associative","Prediction rows dominate","Hub measures depend on the retained network",
               "QC does not establish causality","Single BMEC dataset; association is not regulation","All displayed directional tests are nonconfirmatory after FDR correction",
               "Term redundancy remains; representative terms are not independent replications"))
write_csv(trace,file.path(out_dir,"figure_traceability_manifest.csv"))

message("Publication figure set created in: ", out_dir)
