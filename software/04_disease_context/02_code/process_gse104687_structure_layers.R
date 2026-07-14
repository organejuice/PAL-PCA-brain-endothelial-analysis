#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
})

root <- normalizePath(getwd(), mustWork = TRUE)

input_dir <- file.path(root, "no_bias_pipeline", "04_disease_context", "01_inputs", "provenance_rebuild", "GSE104687")
out_dir <- file.path(root, "no_bias_pipeline", "04_disease_context", "04_outputs", "processed_omics_rebuild", "structure_layers", "GSE104687")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

expr_path <- file.path(input_dir, "GSE104687_RIN_corrected_FPKM.csv.gz")
meta_path <- file.path(input_dir, "GSE104687_sample_metadata.csv")

parse_age <- function(x) {
  x <- as.character(x)
  vapply(x, function(value) {
    if (is.na(value) || value == "" || value == "NA") return(NA_real_)
    if (grepl("\\+", value)) return(as.numeric(sub("\\+", "", value)))
    if (grepl("-", value)) {
      parts <- as.numeric(strsplit(value, "-", fixed = TRUE)[[1]])
      return(mean(parts, na.rm = TRUE))
    }
    suppressWarnings(as.numeric(value))
  }, numeric(1))
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9_.-]+", "_", x)
}

metadata <- read.csv(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
expr <- read.csv(gzfile(expr_path), stringsAsFactors = FALSE, check.names = FALSE)
colnames(expr)[1] <- "gene"
expr$gene <- toupper(trimws(expr$gene))
expr <- expr[expr$gene != "" & !duplicated(expr$gene), , drop = FALSE]
rownames(expr) <- expr$gene
expr_mat <- as.matrix(expr[, setdiff(colnames(expr), "gene"), drop = FALSE])
mode(expr_mat) <- "numeric"

metadata$expression_matrix_sample_id <- as.character(metadata$expression_matrix_sample_id)
metadata$age_numeric <- parse_age(metadata$age_at_death)
metadata$disease_group <- ifelse(metadata$act_demented == "Dementia", "Dementia", "No_Dementia")
metadata$sex_factor <- factor(metadata$sex)
metadata$tbi_factor <- factor(metadata$ever_tbi_w_loc)

regions <- c("cortical_white_matter", "hippocampus", "parietal_cortex", "temporal_cortex")
summary_rows <- list()

for (region in regions) {
  sub_meta <- metadata[metadata$structure_layer == region, , drop = FALSE]
  sample_ids <- intersect(sub_meta$expression_matrix_sample_id, colnames(expr_mat))
  sub_meta <- sub_meta[match(sample_ids, sub_meta$expression_matrix_sample_id), , drop = FALSE]
  sub_expr <- expr_mat[, sample_ids, drop = FALSE]

  keep_samples <- !is.na(sub_meta$age_numeric) &
    sub_meta$disease_group %in% c("Dementia", "No_Dementia") &
    !is.na(sub_meta$sex_factor) &
    !is.na(sub_meta$tbi_factor)
  sub_meta <- sub_meta[keep_samples, , drop = FALSE]
  sub_expr <- sub_expr[, sub_meta$expression_matrix_sample_id, drop = FALSE]

  disease <- factor(sub_meta$disease_group, levels = c("No_Dementia", "Dementia"))
  design <- model.matrix(~ disease + age_numeric + sex_factor + tbi_factor, data = sub_meta)
  fit <- lmFit(sub_expr, design)
  fit <- eBayes(fit, trend = TRUE)
  coef_name <- "diseaseDementia"
  tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  result <- data.frame(
    gene = rownames(tt),
    log2FC = tt$logFC,
    pvalue = tt$P.Value,
    padj = tt$adj.P.Val,
    direction = ifelse(tt$logFC > 0, "up_in_model", ifelse(tt$logFC < 0, "down_in_model", "unchanged")),
    statistic = tt$t,
    average_expression = tt$AveExpr,
    stringsAsFactors = FALSE
  )
  out_path <- file.path(out_dir, paste0("GSE104687_", safe_name(region), "_dementia_vs_no_dementia_limma.csv"))
  write.csv(result, out_path, row.names = FALSE)

  retained <- result[!is.na(result$padj) & result$padj <= 0.05 & abs(result$log2FC) >= 0.25, , drop = FALSE]
  summary_rows[[region]] <- data.frame(
    target_set_id = paste0("GSE104687_", region, "_dementia"),
    structure_layer = region,
    n_samples = nrow(sub_meta),
    dementia_samples = sum(disease == "Dementia"),
    control_samples = sum(disease == "No_Dementia"),
    tested_genes = nrow(result),
    retained_rows = nrow(retained),
    up_in_model = sum(retained$log2FC > 0),
    down_in_model = sum(retained$log2FC < 0),
    method = "RIN-corrected log2 FPKM; limma linear model disease + age + sex + TBI; eBayes trend",
    output = out_path,
    stringsAsFactors = FALSE
  )
}

summary <- do.call(rbind, summary_rows)
write.csv(summary, file.path(out_dir, "GSE104687_structure_layer_processing_summary.csv"), row.names = FALSE)
print(summary)
