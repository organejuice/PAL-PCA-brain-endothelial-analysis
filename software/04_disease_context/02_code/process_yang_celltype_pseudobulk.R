#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(edgeR)
})

project <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
step <- file.path(project, "no_bias_pipeline", "04_disease_context")
raw_root <- file.path(
  step, "01_inputs", "cell_layer_datasets", "02_raw_public_downloads",
  "YANG2022_GSE163577_VINESEQ_AD", "extracted_GSE163577_RAW"
)
meta_dir <- file.path(
  step, "01_inputs", "cell_layer_datasets", "03_cell_metadata",
  "YANG2022_GSE163577_VINESEQ_AD"
)
out_dir <- file.path(step, "04_outputs", "processed_omics_rebuild", "cell_layer_freeze", "YANG2022_celltype")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

padj_threshold <- 0.05
abs_log2fc_threshold <- 0.25
min_cells_per_sample_celltype <- 20L
min_samples_per_group <- 3L

rel <- function(path) {
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  prefix <- paste0(project, "/")
  if (startsWith(p, prefix)) substring(p, nchar(prefix) + 1) else p
}

safe_name <- function(value) {
  x <- iconv(value, to = "ASCII//TRANSLIT", sub = "")
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  tolower(x)
}

cell_layer_map <- c(
  "Arterial" = "brain_endothelial_arterial",
  "Capillary" = "brain_endothelial_capillary",
  "Veinous" = "brain_endothelial_venous",
  "Pericyte" = "brain_pericyte",
  "SMC" = "brain_smooth_muscle",
  "P. Fibro" = "brain_perivascular_fibroblast",
  "M. Fibro" = "brain_meningeal_fibroblast",
  "Microglia/Mφ" = "brain_microglia_macrophage",
  "Astrocyte" = "brain_astrocyte",
  "Ependymal" = "brain_ependymal",
  "Neuron" = "brain_neuron",
  "OPC" = "brain_opc",
  "Oligo" = "brain_oligodendrocyte",
  "T cell" = "brain_t_cell"
)

formal_vascular_cell_types <- c("Arterial", "Capillary", "Veinous", "Pericyte", "SMC", "P. Fibro", "M. Fibro")

read_10x_tar <- function(tar_path) {
  tmp <- tempfile("tenx_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  utils::untar(tar_path, exdir = tmp)
  dirs <- list.dirs(tmp, recursive = FALSE, full.names = TRUE)
  if (!length(dirs)) stop("No 10x directory found in ", tar_path)
  d <- dirs[[1]]
  features_path <- file.path(d, "features.tsv.gz")
  barcodes_path <- file.path(d, "barcodes.tsv.gz")
  matrix_path <- file.path(d, "matrix.mtx.gz")
  if (!all(file.exists(c(features_path, barcodes_path, matrix_path)))) {
    stop("Missing 10x files in ", tar_path)
  }
  features <- utils::read.delim(gzfile(features_path), header = FALSE, stringsAsFactors = FALSE)
  barcodes <- utils::read.delim(gzfile(barcodes_path), header = FALSE, stringsAsFactors = FALSE)[[1]]
  mat <- Matrix::readMM(gzfile(matrix_path))
  genes <- if (ncol(features) >= 2) features[[2]] else features[[1]]
  genes <- toupper(trimws(as.character(genes)))
  keep <- nzchar(genes) & !is.na(genes)
  mat <- mat[keep, , drop = FALSE]
  genes <- genes[keep]
  rownames(mat) <- genes
  colnames(mat) <- as.character(barcodes)
  list(mat = mat, genes = genes, barcodes = as.character(barcodes))
}

collapse_gene_vector <- function(values, genes) {
  collapsed <- tapply(as.numeric(values), genes, sum, na.rm = TRUE)
  collapsed[!is.na(names(collapsed)) & nzchar(names(collapsed))]
}

run_edgeR <- function(counts, groups, dataset_id) {
  groups <- factor(groups, levels = c("control", "model"))
  keep_samples <- !is.na(groups) & groups %in% c("control", "model")
  counts <- counts[, keep_samples, drop = FALSE]
  groups <- droplevels(groups[keep_samples])
  if (nlevels(groups) < 2 || any(table(groups) < min_samples_per_group)) {
    stop(dataset_id, " lacks enough control/model sample-region replicates.")
  }
  y <- DGEList(counts = counts, group = groups)
  keep_genes <- filterByExpr(y, group = groups)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ groups)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  test <- glmQLFTest(fit, coef = "groupsmodel")
  tab <- topTags(test, n = Inf, sort.by = "none")$table
  data.frame(
    gene = rownames(tab),
    log2FC = tab$logFC,
    pvalue = tab$PValue,
    padj = tab$FDR,
    direction = ifelse(tab$logFC > 0, "up_in_model", "down_in_model"),
    stringsAsFactors = FALSE
  )
}

meta_path <- file.path(meta_dir, "meta.tsv")
suffix_map_path <- file.path(out_dir, "..", "YANG2022_cellbrowser_sample_suffix_map.csv")
if (!file.exists(meta_path)) stop("Missing Cell Browser metadata: ", meta_path)
if (!file.exists(suffix_map_path)) {
  stop("Missing suffix validation map. Run validate_yang_cellbrowser_metadata.py first: ", suffix_map_path)
}

meta <- utils::read.delim(meta_path, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE)
suffix_map <- utils::read.csv(suffix_map_path, stringsAsFactors = FALSE, check.names = FALSE)
meta$barcode_base <- sub("_[0-9]+$", "", meta$Cell)
meta$sample_suffix <- as.integer(sub("^.*_([0-9]+)$", "\\1", meta$Cell))
meta$group <- ifelse(meta$Treat == "AD", "model", ifelse(meta$Treat == "Control", "control", NA_character_))

pseudobulk <- list()
sample_records <- list()
sample_i <- 1L

for (i in seq_len(nrow(suffix_map))) {
  row <- suffix_map[i, ]
  tar_path <- file.path(project, row$local_tar)
  suffix <- as.integer(row$sample_suffix)
  sub <- meta[meta$sample_suffix == suffix, , drop = FALSE]
  if (!nrow(sub)) next
  tenx <- read_10x_tar(tar_path)
  barcode_index <- match(sub$barcode_base, colnames(tenx$mat))
  if (any(is.na(barcode_index))) {
    stop("Metadata barcodes not found in local 10x matrix for suffix ", suffix)
  }
  sub$matrix_col <- barcode_index
  for (cell_type in sort(unique(sub$Cell_Type))) {
    sub_ct <- sub[sub$Cell_Type == cell_type, , drop = FALSE]
    n_cells <- nrow(sub_ct)
    if (n_cells < min_cells_per_sample_celltype) next
    cols <- sub_ct$matrix_col
    vec <- Matrix::rowSums(tenx$mat[, cols, drop = FALSE])
    collapsed <- collapse_gene_vector(vec, rownames(tenx$mat))
    key <- cell_type
    pseudobulk[[key]][[row$sample_region_values]] <- collapsed
    sample_records[[sample_i]] <- data.frame(
      cell_type = cell_type,
      cell_layer = ifelse(cell_type %in% names(cell_layer_map), cell_layer_map[[cell_type]], paste0("brain_", safe_name(cell_type))),
      sample_region = row$sample_region_values,
      sample = row$sample_values,
      region = row$region_values,
      gsm = row$gsm,
      group = unique(sub_ct$group)[1],
      treat = unique(sub_ct$Treat)[1],
      cells = n_cells,
      stringsAsFactors = FALSE
    )
    sample_i <- sample_i + 1L
  }
}

sample_celltype_summary <- if (length(sample_records)) do.call(rbind, sample_records) else data.frame()
utils::write.csv(sample_celltype_summary, file.path(out_dir, "YANG2022_celltype_pseudobulk_sample_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")

summary_rows <- list()
summary_i <- 1L
for (cell_type in sort(names(pseudobulk))) {
  samples <- names(pseudobulk[[cell_type]])
  meta_ct <- sample_celltype_summary[sample_celltype_summary$cell_type == cell_type, , drop = FALSE]
  group_counts <- table(meta_ct$group)
  enough <- all(c("control", "model") %in% names(group_counts)) && all(group_counts[c("control", "model")] >= min_samples_per_group)
  cell_layer <- ifelse(cell_type %in% names(cell_layer_map), cell_layer_map[[cell_type]], paste0("brain_", safe_name(cell_type)))
  is_vascular <- cell_type %in% formal_vascular_cell_types
  status <- if (enough && is_vascular) {
    "processed_formal_candidate"
  } else if (enough) {
    "processed_annotation_only_nonvascular"
  } else {
    "skipped_insufficient_replicates"
  }
  output <- ""
  result_rows <- 0L
  retained_rows <- 0L
  if (enough) {
    all_genes <- sort(unique(unlist(lapply(pseudobulk[[cell_type]], names), use.names = FALSE)))
    counts <- matrix(0, nrow = length(all_genes), ncol = length(samples), dimnames = list(all_genes, samples))
    for (sample in samples) {
      vec <- pseudobulk[[cell_type]][[sample]]
      counts[names(vec), sample] <- vec
    }
    groups <- meta_ct$group[match(samples, meta_ct$sample_region)]
    dataset_id <- paste0("YANG2022_GSE163577_VINESEQ_AD_", safe_name(cell_type))
    res <- run_edgeR(counts, groups, dataset_id)
    res$dataset_id <- dataset_id
    res$cell_type <- cell_type
    res$cell_layer <- cell_layer
    res$source_basis <- "sample-region x Cell Browser cell type pseudobulk from public GSE163577 10x matrices and UCSC Cell Browser brain-vasc-atlas metadata"
    output <- file.path(out_dir, paste0(dataset_id, "_pseudobulk_deg.csv"))
    utils::write.csv(res, output, row.names = FALSE, fileEncoding = "UTF-8")
    result_rows <- nrow(res)
    retained_rows <- sum(res$padj <= padj_threshold & abs(res$log2FC) >= abs_log2fc_threshold, na.rm = TRUE)
  }
  summary_rows[[summary_i]] <- data.frame(
    cell_type = cell_type,
    cell_layer = cell_layer,
    status = status,
    total_cells = sum(meta_ct$cells),
    sample_regions = length(unique(meta_ct$sample_region)),
    control_sample_regions = unname(group_counts["control"]),
    model_sample_regions = unname(group_counts["model"]),
    result_rows = result_rows,
    retained_rows = retained_rows,
    output = if (nzchar(output)) rel(output) else "",
    stringsAsFactors = FALSE
  )
  summary_i <- summary_i + 1L
}

summary <- if (length(summary_rows)) do.call(rbind, summary_rows) else data.frame()
utils::write.csv(summary, file.path(out_dir, "YANG2022_celltype_pseudobulk_processing_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")

report <- c(
  "# YANG2022 cell-type pseudobulk processing report",
  "",
  "Public UCSC Cell Browser `brain-vasc-atlas` metadata was used to split GSE163577 10x matrices into sample-region x cell-type pseudobulk count profiles.",
  "The Cell Browser metadata is a QC-filtered subset of the local GEO CellRanger filtered barcodes; each metadata suffix maps to one local GSM tar and has zero metadata barcodes absent from the matched local matrix.",
  paste0("Minimum cells per sample-region x cell type: ", min_cells_per_sample_celltype),
  paste0("Minimum sample-regions per group: ", min_samples_per_group),
  "",
  paste(capture.output(print(summary)), collapse = "\n"),
  ""
)
writeLines(report, file.path(out_dir, "YANG2022_celltype_pseudobulk_processing_report.md"), useBytes = TRUE)

cat(jsonlite::toJSON(summary, auto_unbox = TRUE, pretty = TRUE))
