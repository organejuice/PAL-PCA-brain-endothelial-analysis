#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(UCell)
})

args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else args[[1]]
root <- normalizePath(file.path(dirname(script_path), "..", ".."), winslash = "/", mustWork = FALSE)
project <- normalizePath(file.path(root, ".."), winslash = "/", mustWork = FALSE)

candidate_path <- file.path(root, "05_intersection", "04_outputs", "refined_structure_cell_intersection.csv")
manifest_path <- file.path(root, "06_network", "01_inputs", "single_cell_input_manifest.csv")
out_dir <- file.path(root, "06_network", "04_outputs", "cell_state_signature")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

canon_gene <- function(x) toupper(trimws(as.character(x)))

bh_fdr <- function(p) {
  p <- ifelse(is.na(p), 1, p)
  p.adjust(p, method = "BH")
}

cell_type_map <- list(
  brain_endothelial = c("Capillary", "Veinous", "Arterial"),
  brain_endothelial_capillary = c("Capillary"),
  brain_endothelial_venous = c("Veinous"),
  brain_pericyte = c("Pericyte")
)

resolve_path <- function(path_value) {
  if (is.na(path_value) || !nzchar(path_value)) return("")
  path_value <- as.character(path_value)
  if (grepl("^[A-Za-z]:[/\\\\]", path_value) || startsWith(path_value, "/")) {
    return(normalizePath(path_value, winslash = "/", mustWork = FALSE))
  }
  normalizePath(file.path(project, path_value), winslash = "/", mustWork = FALSE)
}

read_candidates <- function() {
  raw <- read.csv(candidate_path, check.names = FALSE, stringsAsFactors = FALSE)
  df <- data.frame(
    gene_symbol = canon_gene(raw[["Gene symbol"]]),
    layer_type = "cell_layer",
    layer_name = as.character(raw[["cell_layer"]]),
    cell_logfc = suppressWarnings(as.numeric(raw[["mean_log2FC"]])),
    cell_adj_p_value = suppressWarnings(as.numeric(raw[["min_padj"]])),
    stringsAsFactors = FALSE
  )
  df$cell_logfc[is.na(df$cell_logfc)] <- 0
  df$cell_adj_p_value[is.na(df$cell_adj_p_value)] <- 1
  df$analysis_unit <- paste0("cell_layer:", df$layer_name)
  df <- df[nzchar(df$gene_symbol), ]
  df[!duplicated(df[c("analysis_unit", "gene_symbol")]), ]
}

build_signatures <- function(candidates) {
  units <- unique(candidates$analysis_unit)
  out <- list()
  for (unit in units) {
    sub <- candidates[candidates$analysis_unit == unit, ]
    out[[unit]] <- list(
      up = sort(unique(sub$gene_symbol[sub$cell_logfc > 0])),
      down = sort(unique(sub$gene_symbol[sub$cell_logfc < 0]))
    )
  }
  out
}

untar_10x <- function(tar_path) {
  tmp <- tempfile("yang10x_")
  dir.create(tmp)
  utils::untar(tar_path, exdir = tmp)
  files <- list.files(tmp, recursive = TRUE, full.names = TRUE)
  pick <- function(suffix) {
    hit <- files[endsWith(files, suffix)]
    if (length(hit) != 1) stop(sprintf("Expected one %s in %s; found %d", suffix, tar_path, length(hit)))
    hit[[1]]
  }
  list(
    tmp = tmp,
    matrix = pick("matrix.mtx.gz"),
    features = pick("features.tsv.gz"),
    barcodes = pick("barcodes.tsv.gz")
  )
}

read_10x_tar <- function(tar_path) {
  paths <- untar_10x(tar_path)
  on.exit(unlink(paths$tmp, recursive = TRUE, force = TRUE), add = TRUE)
  mat <- Matrix::readMM(gzfile(paths$matrix))
  features <- read.delim(gzfile(paths$features), header = FALSE, stringsAsFactors = FALSE)
  barcodes <- read.delim(gzfile(paths$barcodes), header = FALSE, stringsAsFactors = FALSE)[[1]]
  gene_col <- if (ncol(features) >= 2) 2 else 1
  rownames(mat) <- canon_gene(features[[gene_col]])
  colnames(mat) <- as.character(barcodes)
  as(mat, "dgCMatrix")
}

score_sample <- function(mat, meta, signatures) {
  feature_list <- list()
  name_map <- data.frame()
  for (unit in names(signatures)) {
    layer <- sub("^cell_layer:", "", unit)
    if (length(signatures[[unit]]$up) > 0) {
      nm <- paste0(gsub("[^A-Za-z0-9]+", "_", layer), "_up")
      feature_list[[nm]] <- signatures[[unit]]$up
      name_map <- rbind(name_map, data.frame(analysis_unit = unit, score_name = nm, direction = "up"))
    }
    if (length(signatures[[unit]]$down) > 0) {
      nm <- paste0(gsub("[^A-Za-z0-9]+", "_", layer), "_down")
      feature_list[[nm]] <- signatures[[unit]]$down
      name_map <- rbind(name_map, data.frame(analysis_unit = unit, score_name = nm, direction = "down"))
    }
  }
  present_features <- lapply(feature_list, function(g) intersect(g, rownames(mat)))
  present_features <- present_features[lengths(present_features) > 0]
  if (!length(present_features)) return(data.frame())
  scores <- UCell::ScoreSignatures_UCell(
    matrix = mat,
    features = present_features,
    maxRank = min(1500, nrow(mat)),
    ncores = 1,
    chunk.size = 1000
  )
  scores <- as.data.frame(scores)
  scores$Cell <- rownames(scores)
  out <- list()
  for (unit in names(signatures)) {
    layer <- sub("^cell_layer:", "", unit)
    mapped <- cell_type_map[[layer]]
    if (is.null(mapped)) next
    cells <- meta$Cell[meta$Cell_Type %in% mapped]
    cells <- intersect(cells, scores$Cell)
    if (!length(cells)) next
    up_name <- paste0(gsub("[^A-Za-z0-9]+", "_", layer), "_up_UCell")
    down_name <- paste0(gsub("[^A-Za-z0-9]+", "_", layer), "_down_UCell")
    up_score <- if (up_name %in% colnames(scores)) scores[cells, up_name] else rep(0, length(cells))
    down_score <- if (down_name %in% colnames(scores)) scores[cells, down_name] else rep(0, length(cells))
    direction_score <- up_score - down_score
    out[[unit]] <- data.frame(
      analysis_unit = unit,
      cell_type_set = paste(mapped, collapse = ";"),
      cell_count = length(cells),
      signature_score_mean = mean(direction_score, na.rm = TRUE),
      signature_score_median = median(direction_score, na.rm = TRUE),
      n_up_genes_present = length(intersect(signatures[[unit]]$up, rownames(mat))),
      n_down_genes_present = length(intersect(signatures[[unit]]$down, rownames(mat))),
      n_up_genes_requested = length(signatures[[unit]]$up),
      n_down_genes_requested = length(signatures[[unit]]$down),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}

main <- function() {
  candidates <- read_candidates()
  manifest <- read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE)
  row <- manifest[manifest$dataset_id == "YANG2022_GSE163577_VINESEQ_AD", ][1, ]
  data_dir <- resolve_path(row$matrix_path)
  meta_path <- resolve_path(row$metadata_path)
  meta <- read.delim(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
  meta$source_suffix <- as.integer(sub(".*_(\\d+)$", "\\1", meta$Cell))
  suffix_info <- aggregate(
    Cell ~ source_suffix + Sample + Treat + Region,
    data = meta,
    FUN = length
  )
  suffix_info <- suffix_info[order(suffix_info$source_suffix), ]
  tar_files <- sort(list.files(data_dir, pattern = "filtered_feature_bc_matrix\\.tar\\.gz$", full.names = TRUE))
  if (length(tar_files) != nrow(suffix_info)) {
    stop(sprintf("YANG tar count (%d) does not match metadata suffix count (%d)", length(tar_files), nrow(suffix_info)))
  }
  signatures <- build_signatures(candidates)
  sample_rows <- list()
  for (i in seq_along(tar_files)) {
    info <- suffix_info[i, ]
    message(sprintf("UCell scoring %s (%s, suffix %s)", basename(tar_files[[i]]), info$Sample, info$source_suffix))
    mat <- read_10x_tar(tar_files[[i]])
    colnames(mat) <- paste0(colnames(mat), "_", info$source_suffix)
    sample_meta <- meta[meta$source_suffix == info$source_suffix, ]
    keep_cells <- sample_meta$Cell[sample_meta$Cell_Type %in% unique(unlist(cell_type_map))]
    keep_cells <- intersect(keep_cells, colnames(mat))
    if (!length(keep_cells)) next
    mat <- mat[, keep_cells, drop = FALSE]
    sample_meta <- sample_meta[sample_meta$Cell %in% keep_cells, ]
    scored <- score_sample(mat, sample_meta, signatures)
    if (!nrow(scored)) next
    scored$dataset_id <- "YANG2022_GSE163577_VINESEQ_AD"
    scored$sample <- info$Sample
    scored$condition <- info$Treat
    scored$region <- info$Region
    scored$source_tar <- basename(tar_files[[i]])
    scored$cell_state_method <- "exact_ucell_sample_level_directional_signature"
    scored$ucell_status <- "exact_ucell"
    sample_rows[[length(sample_rows) + 1]] <- scored
  }
  sample_df <- do.call(rbind, sample_rows)
  sample_df <- sample_df[, c(
    "dataset_id", "analysis_unit", "sample", "condition", "region", "cell_type_set", "cell_count",
    "signature_score_mean", "signature_score_median", "n_up_genes_present", "n_down_genes_present",
    "n_up_genes_requested", "n_down_genes_requested", "source_tar", "cell_state_method", "ucell_status"
  )]

  comparisons <- list()
  for (unit in unique(sample_df$analysis_unit)) {
    sub <- sample_df[sample_df$analysis_unit == unit, ]
    case <- sub$signature_score_mean[sub$condition == "AD"]
    ctrl <- sub$signature_score_mean[sub$condition == "Control"]
    p <- if (length(case) >= 2 && length(ctrl) >= 2) {
      suppressWarnings(t.test(case, ctrl)$p.value)
    } else {
      1
    }
    comparisons[[unit]] <- data.frame(
      dataset_id = "YANG2022_GSE163577_VINESEQ_AD",
      analysis_unit = unit,
      case_n_samples = length(case),
      control_n_samples = length(ctrl),
      case_mean = if (length(case)) mean(case) else NA_real_,
      control_mean = if (length(ctrl)) mean(ctrl) else NA_real_,
      ucell_delta_disease_vs_control = if (length(case) && length(ctrl)) mean(case) - mean(ctrl) else NA_real_,
      ucell_p_value = ifelse(is.na(p), 1, p),
      cell_state_method = "exact_ucell_sample_level_directional_signature",
      ucell_status = "exact_ucell",
      stringsAsFactors = FALSE
    )
  }
  comparison_df <- do.call(rbind, comparisons)
  comparison_df$ucell_fdr <- bh_fdr(comparison_df$ucell_p_value)
  comparison_df$cell_state_support_tier <- ifelse(
    comparison_df$ucell_delta_disease_vs_control <= 0, "opposite_or_none",
    ifelse(comparison_df$ucell_fdr < 0.05, "strong",
      ifelse(comparison_df$ucell_p_value < 0.05, "moderate", "weak")
    )
  )

  summary <- merge(candidates, comparison_df[, c(
    "dataset_id", "analysis_unit", "case_n_samples", "control_n_samples",
    "ucell_delta_disease_vs_control", "ucell_p_value", "ucell_fdr",
    "cell_state_support_tier", "cell_state_method", "ucell_status"
  )], by = "analysis_unit", all.x = TRUE)
  summary$cell_state_score <- ifelse(summary$cell_state_support_tier == "strong", 1.0,
    ifelse(summary$cell_state_support_tier == "moderate", 0.6,
      ifelse(summary$cell_state_support_tier == "weak", 0.2, 0.0)
    )
  )
  summary$gene <- summary$gene_symbol

  write.csv(sample_df, file.path(out_dir, "cell_state_sample_signature_scores.csv"), row.names = FALSE)
  write.csv(comparison_df, file.path(out_dir, "ucell_celltype_disease_comparison.csv"), row.names = FALSE)
  write.csv(summary, file.path(out_dir, "cell_state_validation_summary.csv"), row.names = FALSE)
  cat(sprintf('{"project":"UCell","status":"computed_exact_ucell","sample_rows":%d,"candidate_rows":%d}\n', nrow(sample_df), nrow(summary)))
}

main()
