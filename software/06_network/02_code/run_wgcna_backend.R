suppressPackageStartupMessages({
  library(WGCNA)
})

options(stringsAsFactors = FALSE)
disableWGCNAThreads()

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 9) {
  stop("Usage: Rscript run_wgcna_backend.R <expr_csv> <trait_csv> <out_dir> <min_module_size> <trait_fdr> <trait_abs_cor> <kme_abs_cutoff> <merge_cut_height> <powers_csv>")
}

expr_path <- args[[1]]
trait_path <- args[[2]]
out_dir <- args[[3]]
min_module_size <- as.integer(args[[4]])
trait_fdr <- as.numeric(args[[5]])
trait_abs_cor <- as.numeric(args[[6]])
kme_abs_cutoff <- as.numeric(args[[7]])
merge_cut_height <- as.numeric(args[[8]])
powers <- as.integer(strsplit(args[[9]], ",", fixed = TRUE)[[1]])

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

expr <- read.csv(expr_path, check.names = FALSE, row.names = 1)
trait <- read.csv(trait_path, check.names = FALSE)

expr <- as.data.frame(lapply(expr, as.numeric), check.names = FALSE)
rownames(expr) <- rownames(read.csv(expr_path, check.names = FALSE, row.names = 1))
sample_ids <- intersect(colnames(expr), trait$sample_id)
if (length(sample_ids) < 6) {
  stop("Need at least six grouped samples for WGCNA.")
}

trait <- trait[match(sample_ids, trait$sample_id), , drop = FALSE]
datExpr <- as.data.frame(t(expr[, sample_ids, drop = FALSE]), check.names = FALSE)
datExpr <- datExpr[, apply(datExpr, 2, sd, na.rm = TRUE) > 0, drop = FALSE]

gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
  trait <- trait[match(rownames(datExpr), trait$sample_id), , drop = FALSE]
}
if (ncol(datExpr) < min_module_size) {
  stop("Too few variable genes after WGCNA goodSamplesGenes filtering.")
}

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = "unsigned",
  corFnc = "cor",
  corOptions = list(use = "pairwise.complete.obs"),
  verbose = 0
)
fit <- as.data.frame(sft$fitIndices)
names(fit) <- make.names(names(fit))
power_col <- if ("Power" %in% names(fit)) "Power" else names(fit)[1]
r2_col <- if ("SFT.R.sq" %in% names(fit)) "SFT.R.sq" else grep("SFT.*R", names(fit), value = TRUE)[1]
conn_col <- if ("mean.k." %in% names(fit)) "mean.k." else grep("mean", names(fit), value = TRUE)[1]
fit_out <- data.frame(
  soft_power = fit[[power_col]],
  scale_free_r2 = fit[[r2_col]],
  mean_connectivity = fit[[conn_col]]
)
passing <- fit_out[fit_out$scale_free_r2 >= 0.80, , drop = FALSE]
if (nrow(passing) > 0) {
  soft_power <- passing$soft_power[[1]]
} else {
  soft_power <- fit_out$soft_power[[which.max(fit_out$scale_free_r2)]]
}

net <- blockwiseModules(
  datExpr,
  power = soft_power,
  networkType = "unsigned",
  TOMType = "unsigned",
  corType = "pearson",
  minModuleSize = min_module_size,
  mergeCutHeight = merge_cut_height,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  maxBlockSize = max(5000, ncol(datExpr) + 1),
  saveTOMs = FALSE,
  verbose = 0
)

raw_labels <- net$colors
module_sizes <- sort(table(raw_labels[raw_labels != 0]), decreasing = TRUE)
module_map <- setNames(sprintf("M%03d", seq_along(module_sizes)), names(module_sizes))
module_ids <- ifelse(raw_labels == 0, "grey", module_map[as.character(raw_labels)])
module_ids[is.na(module_ids)] <- "grey"

membership <- data.frame(
  gene = colnames(datExpr),
  module = module_ids,
  stringsAsFactors = FALSE
)

module_trait_rows <- list()
kme_rows <- list()
trait_vector <- as.numeric(trait$trait_model)
for (module in sort(unique(module_ids))) {
  genes <- membership$gene[membership$module == module]
  if (module == "grey" || length(genes) < min_module_size) {
    next
  }
  me <- moduleEigengenes(datExpr[, genes, drop = FALSE], colors = rep(module, length(genes)))$eigengenes[, 1]
  avg <- rowMeans(datExpr[, genes, drop = FALSE], na.rm = TRUE)
  if (suppressWarnings(cor(me, avg, use = "pairwise.complete.obs")) < 0) {
    me <- -me
  }
  r <- suppressWarnings(cor(me, trait_vector, use = "pairwise.complete.obs"))
  if (!is.finite(r)) r <- 0
  p <- corPvalueStudent(r, nrow(datExpr))
  module_trait_rows[[module]] <- data.frame(
    module = module,
    module_gene_count = length(genes),
    trait = "model_vs_control",
    module_trait_cor = r,
    module_trait_pvalue = p,
    soft_power = soft_power,
    stringsAsFactors = FALSE
  )
  gene_kme <- suppressWarnings(cor(datExpr[, genes, drop = FALSE], me, use = "pairwise.complete.obs"))
  gene_kme[!is.finite(gene_kme)] <- 0
  gene_p <- corPvalueStudent(gene_kme, nrow(datExpr))
  kme_rows[[module]] <- data.frame(
    gene = genes,
    module = module,
    kME = as.numeric(gene_kme),
    kME_pvalue = as.numeric(gene_p),
    stringsAsFactors = FALSE
  )
}

module_trait <- if (length(module_trait_rows)) {
  do.call(rbind, module_trait_rows)
} else {
  data.frame(
    module = character(),
    module_gene_count = integer(),
    trait = character(),
    module_trait_cor = numeric(),
    module_trait_pvalue = numeric(),
    soft_power = numeric(),
    module_trait_padj = numeric(),
    trait_associated = logical(),
    stringsAsFactors = FALSE
  )
}
if (nrow(module_trait) > 0) {
  module_trait$module_trait_padj <- p.adjust(module_trait$module_trait_pvalue, method = "BH")
  module_trait$trait_associated <- module_trait$module_trait_padj <= trait_fdr & abs(module_trait$module_trait_cor) >= trait_abs_cor
}

kme_df <- if (length(kme_rows)) do.call(rbind, kme_rows) else data.frame(gene = character(), module = character(), kME = numeric(), kME_pvalue = numeric())
membership <- merge(membership, kme_df, by = c("gene", "module"), all.x = TRUE)
membership$kME[is.na(membership$kME)] <- 0
membership$kME_pvalue[is.na(membership$kME_pvalue)] <- 1

membership <- merge(membership, module_trait[, c("module", "module_trait_cor", "module_trait_pvalue", "module_trait_padj", "trait_associated")], by = "module", all.x = TRUE)
membership$trait_associated[is.na(membership$trait_associated)] <- FALSE
membership$module_hub_gene <- abs(membership$kME) >= kme_abs_cutoff & membership$trait_associated
names(membership)[names(membership) == "trait_associated"] <- "trait_associated_module"

write.csv(membership, file.path(out_dir, "membership.csv"), row.names = FALSE)
write.csv(module_trait, file.path(out_dir, "module_trait.csv"), row.names = FALSE)
write.csv(fit_out, file.path(out_dir, "power_fit.csv"), row.names = FALSE)
writeLines(as.character(packageVersion("WGCNA")), file.path(out_dir, "wgcna_version.txt"))
