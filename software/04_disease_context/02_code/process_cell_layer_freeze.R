#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(edgeR)
})

project <- normalizePath(file.path(getwd()), winslash = "/", mustWork = TRUE)
step <- file.path(project, "no_bias_pipeline", "04_disease_context")
freeze_root <- file.path(step, "01_inputs", "cell_layer_datasets")
raw_root <- file.path(freeze_root, "02_raw_public_downloads")
out_dir <- file.path(step, "04_outputs", "processed_omics_rebuild", "cell_layer_freeze")
report_dir <- file.path(step, "06_report")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

padj_threshold <- 0.05
abs_log2fc_threshold <- 0.25

rel <- function(path) {
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  prefix <- paste0(project, "/")
  if (startsWith(p, prefix)) {
    substring(p, nchar(prefix) + 1)
  } else {
    p
  }
}

read_gzip_raw_once <- function(bytes) {
  tmp <- tempfile(fileext = ".gz")
  on.exit(unlink(tmp, force = TRUE), add = TRUE)
  writeBin(bytes, tmp)
  con <- gzfile(tmp, "rb")
  on.exit(close(con), add = TRUE)
  readBin(con, "raw", n = 2000000000L)
}

is_gzip_raw <- function(bytes) {
  length(bytes) >= 2 && all(as.integer(bytes[1:2]) == c(31L, 139L))
}

safe_read_rds_maybe_nested_gzip <- function(path, max_layers = 6) {
  direct <- tryCatch(readRDS(path), error = function(e) e)
  if (!inherits(direct, "error")) {
    return(direct)
  }
  direct_message <- conditionMessage(direct)
  con <- file(path, "rb")
  bytes <- readBin(con, "raw", n = 2000000000L)
  close(con)
  layers <- 0L
  while (is_gzip_raw(bytes) && layers < max_layers) {
    bytes <- read_gzip_raw_once(bytes)
    layers <- layers + 1L
  }
  tryCatch({
    unserialize(bytes)
  }, error = function(e) {
    head_hex <- paste(as.character(bytes[seq_len(min(10, length(bytes)))]), collapse = " ")
    stop(path, " read failed after direct error [", direct_message, "] and gzip fallback error [",
         conditionMessage(e), "]; gzip_layers=", layers, "; decoded_len=", length(bytes), "; decoded_head=", head_hex)
  })
}

collapse_gene_counts <- function(mat, genes) {
  genes <- toupper(trimws(as.character(genes)))
  keep <- nzchar(genes) & !is.na(genes)
  mat <- mat[keep, , drop = FALSE]
  genes <- genes[keep]
  rowsum(as.matrix(mat), group = genes, reorder = FALSE)
}

infer_yang_group <- function(name) {
  base <- basename(name)
  if (grepl("(_AD_|AD_filtered|OAD|H2004_AD|[0-9]+AD_Ctx)", base, ignore.case = TRUE)) {
    return("model")
  }
  if (grepl("(_C_|OC_|O[0-9]+C|_C_filtered)", base, ignore.case = TRUE)) {
    return("control")
  }
  NA_character_
}

read_10x_tar_gene_counts <- function(tar_path) {
  tmp <- tempfile("tenx_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  utils::untar(tar_path, exdir = tmp)
  dirs <- list.dirs(tmp, recursive = FALSE, full.names = TRUE)
  if (!length(dirs)) {
    stop("No 10x directory found in ", tar_path)
  }
  d <- dirs[[1]]
  features_path <- file.path(d, "features.tsv.gz")
  matrix_path <- file.path(d, "matrix.mtx.gz")
  if (!file.exists(features_path) || !file.exists(matrix_path)) {
    stop("Missing features.tsv.gz or matrix.mtx.gz in ", tar_path)
  }
  features <- utils::read.delim(gzfile(features_path), header = FALSE, stringsAsFactors = FALSE)
  mat <- Matrix::readMM(gzfile(matrix_path))
  genes <- if (ncol(features) >= 2) features[[2]] else features[[1]]
  counts <- Matrix::rowSums(mat)
  collapsed <- tapply(as.numeric(counts), toupper(trimws(genes)), sum, na.rm = TRUE)
  collapsed[!is.na(names(collapsed)) & nzchar(names(collapsed))]
}

run_edgeR <- function(counts, groups, dataset_id, min_samples_per_group = 2) {
  groups <- factor(groups, levels = c("control", "model"))
  keep_samples <- !is.na(groups) & groups %in% c("control", "model")
  counts <- counts[, keep_samples, drop = FALSE]
  groups <- droplevels(groups[keep_samples])
  if (nlevels(groups) < 2 || any(table(groups) < min_samples_per_group)) {
    stop(dataset_id, " lacks enough control/model samples for edgeR.")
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

process_yang <- function() {
  dataset_id <- "YANG2022_GSE163577_VINESEQ_AD"
  raw_dir <- file.path(raw_root, dataset_id, "extracted_GSE163577_RAW")
  tar_files <- list.files(raw_dir, pattern = "filtered_feature_bc_matrix\\.tar\\.gz$", full.names = TRUE)
  groups <- vapply(tar_files, infer_yang_group, character(1))
  keep <- !is.na(groups)
  tar_files <- tar_files[keep]
  groups <- groups[keep]
  samples <- sub("_filtered_feature_bc_matrix\\.tar\\.gz$", "", sub("^GSM[0-9]+_", "", basename(tar_files)))

  vectors <- lapply(tar_files, read_10x_tar_gene_counts)
  all_genes <- sort(unique(unlist(lapply(vectors, names), use.names = FALSE)))
  counts <- matrix(0, nrow = length(all_genes), ncol = length(vectors), dimnames = list(all_genes, samples))
  for (i in seq_along(vectors)) {
    counts[names(vectors[[i]]), i] <- vectors[[i]]
  }
  res <- run_edgeR(counts, groups, dataset_id)
  res$dataset_id <- dataset_id
  res$source_basis <- "sample-level pseudobulk from public GSE163577 10x filtered feature matrices"
  out <- file.path(out_dir, paste0(dataset_id, "_pseudobulk_deg.csv"))
  utils::write.csv(res, out, row.names = FALSE, fileEncoding = "UTF-8")
  list(
    dataset_id = dataset_id,
    status = "processed",
    output = rel(out),
    samples = length(samples),
    control_samples = unname(table(groups)["control"]),
    model_samples = unname(table(groups)["model"]),
    input_genes = nrow(counts),
    result_rows = nrow(res),
    retained_rows = sum(res$padj <= padj_threshold & abs(res$log2FC) >= abs_log2fc_threshold, na.rm = TRUE)
  )
}

process_tsartsalis <- function() {
  dataset_id <- "TSARTSALIS2024_AD_BBB_SNRNA"
  raw_dir <- file.path(raw_root, dataset_id, "extracted_GSE252921_RAW")
  counts <- safe_read_rds_maybe_nested_gzip(file.path(raw_dir, "GSM8010381_counts_endo.rds.gz"))
  meta <- safe_read_rds_maybe_nested_gzip(file.path(raw_dir, "GSM8010381_metadata_endo.rds.gz"))
  common <- intersect(colnames(counts), rownames(meta))
  counts <- counts[, common, drop = FALSE]
  meta <- meta[common, , drop = FALSE]
  condition <- ifelse(toupper(meta$type) %in% c("AD", "ALZHEIMER", "ALZHEIMER_DISEASE"), "model",
                      ifelse(toupper(meta$type) %in% c("CT", "CONTROL", "CTRL"), "control", NA))
  sample_id <- make.names(as.character(meta$sample))
  design_pb <- sparse.model.matrix(~ 0 + sample_id)
  pb <- counts %*% design_pb
  colnames(pb) <- sub("^sample_id", "", colnames(pb))
  sample_meta <- aggregate(condition, by = list(sample = sample_id), FUN = function(x) {
    ux <- unique(na.omit(x))
    if (length(ux) == 1) ux else NA_character_
  })
  groups <- sample_meta$x[match(colnames(pb), sample_meta$sample)]
  res <- run_edgeR(as.matrix(pb), groups, dataset_id)
  res$dataset_id <- dataset_id
  res$source_basis <- "sample-level pseudobulk from public GSE252921 endothelial snRNA-seq counts/metadata"
  out <- file.path(out_dir, paste0(dataset_id, "_endo_pseudobulk_deg.csv"))
  utils::write.csv(res, out, row.names = FALSE, fileEncoding = "UTF-8")
  list(
    dataset_id = dataset_id,
    status = "processed",
    output = rel(out),
    cells = length(common),
    samples = ncol(pb),
    control_samples = unname(table(groups)["control"]),
    model_samples = unname(table(groups)["model"]),
    input_genes = nrow(pb),
    result_rows = nrow(res),
    retained_rows = sum(res$padj <= padj_threshold & abs(res$log2FC) >= abs_log2fc_threshold, na.rm = TRUE)
  )
}

rows <- list()
rows[[length(rows) + 1]] <- tryCatch(process_tsartsalis(), error = function(e) list(dataset_id = "TSARTSALIS2024_AD_BBB_SNRNA", status = "error", output = "", reason = conditionMessage(e)))

summary <- do.call(rbind, lapply(rows, function(x) {
  keys <- c("dataset_id", "status", "output", "samples", "control_samples", "model_samples", "cells", "input_genes", "result_rows", "retained_rows", "reason")
  as.data.frame(as.list(setNames(lapply(keys, function(k) if (!is.null(x[[k]])) x[[k]] else NA), keys)), stringsAsFactors = FALSE)
}))
summary_path <- file.path(out_dir, "cell_layer_freeze_processing_summary.csv")
utils::write.csv(summary, summary_path, row.names = FALSE, fileEncoding = "UTF-8")

report <- c(
  "# Cell-layer freeze processing report",
  "",
  "This report converts eligible public frozen cell-layer datasets into Step04-ready gene-level tables.",
  "YANG2022_GSE163577_VINESEQ_AD aggregate processing was deleted from formal inputs. YANG is now processed only by `process_yang_celltype_pseudobulk.R`, using public UCSC Cell Browser `brain-vasc-atlas` Cell_Type metadata to produce cell-type-specific sample-region pseudobulk DEG tables.",
  "TSARTSALIS2024_AD_BBB_SNRNA is fully unfrozen: recursive nested-gzip RDS parsing converts the public endothelial counts/metadata into a reproducible sample-level pseudobulk AD-vs-control gene table, then enables `cell_layer:brain_endothelial` evidence for Step04/Step05.",
  "Authorization-gated cell-layer datasets are removed from the project and are not retained in this no-bias open-data workflow.",
  "",
  paste(capture.output(print(summary)), collapse = "\n"),
  ""
)
writeLines(report, file.path(report_dir, "step4_cell_layer_freeze_processing_report.md"), useBytes = TRUE)
cat(jsonlite::toJSON(rows, auto_unbox = TRUE, pretty = TRUE))
