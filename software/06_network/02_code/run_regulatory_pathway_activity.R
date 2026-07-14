#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(decoupleR)
  library(progeny)
})

args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else args[[1]]
root <- normalizePath(file.path(dirname(script_path), "..", ".."), winslash = "/", mustWork = FALSE)
project <- normalizePath(file.path(root, ".."), winslash = "/", mustWork = FALSE)

candidate_path <- file.path(root, "05_intersection", "04_outputs", "refined_structure_cell_intersection.csv")
manifest_path <- file.path(root, "06_network", "01_inputs", "single_cell_input_manifest.csv")
out_dir <- file.path(root, "06_network", "04_outputs", "regulatory_pathway_activity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

canon_gene <- function(x) toupper(trimws(as.character(x)))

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
    gene = canon_gene(raw[["Gene symbol"]]),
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
  genes <- canon_gene(features[[gene_col]])
  colnames(mat) <- as.character(barcodes)
  list(matrix = as(mat, "dgCMatrix"), genes = genes)
}

collapse_counts_by_gene <- function(mat, genes, cols) {
  if (!length(cols)) return(numeric())
  counts <- Matrix::rowSums(mat[, cols, drop = FALSE])
  collapsed <- tapply(as.numeric(counts), genes, sum)
  collapsed[!is.na(names(collapsed))]
}

build_pseudobulk <- function() {
  manifest <- read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE)
  row <- manifest[manifest$dataset_id == "YANG2022_GSE163577_VINESEQ_AD", ][1, ]
  data_dir <- resolve_path(row$matrix_path)
  meta_path <- resolve_path(row$metadata_path)
  meta <- read.delim(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
  meta$source_suffix <- as.integer(sub(".*_(\\d+)$", "\\1", meta$Cell))
  suffix_info <- aggregate(Cell ~ source_suffix + Sample + Treat + Region, data = meta, FUN = length)
  suffix_info <- suffix_info[order(suffix_info$source_suffix), ]
  tar_files <- sort(list.files(data_dir, pattern = "filtered_feature_bc_matrix\\.tar\\.gz$", full.names = TRUE))
  if (length(tar_files) != nrow(suffix_info)) {
    stop(sprintf("YANG tar count (%d) does not match metadata suffix count (%d)", length(tar_files), nrow(suffix_info)))
  }
  values <- list()
  sample_meta <- list()
  for (i in seq_along(tar_files)) {
    info <- suffix_info[i, ]
    message(sprintf("PROGENy pseudobulk %s (%s, suffix %s)", basename(tar_files[[i]]), info$Sample, info$source_suffix))
    read <- read_10x_tar(tar_files[[i]])
    mat <- read$matrix
    genes <- read$genes
    full_barcodes <- paste0(colnames(mat), "_", info$source_suffix)
    sample_cells <- meta[meta$source_suffix == info$source_suffix, ]
    col_index <- seq_along(full_barcodes)
    names(col_index) <- full_barcodes
    sample_cells$matrix_col <- col_index[sample_cells$Cell]
    sample_cells <- sample_cells[!is.na(sample_cells$matrix_col), ]
    for (layer in names(cell_type_map)) {
      cols <- sample_cells$matrix_col[sample_cells$Cell_Type %in% cell_type_map[[layer]]]
      if (!length(cols)) next
      unit <- paste0("cell_layer:", layer)
      sample_id <- paste(info$Sample, info$Region, info$source_suffix, sep = "|")
      key <- paste(unit, sample_id, sep = "||")
      values[[key]] <- collapse_counts_by_gene(mat, genes, as.integer(cols))
      sample_meta[[key]] <- data.frame(
        analysis_unit = unit,
        sample_id = sample_id,
        sample = info$Sample,
        condition = info$Treat,
        region = info$Region,
        cell_count = length(cols),
        stringsAsFactors = FALSE
      )
    }
  }
  list(values = values, meta = do.call(rbind, sample_meta))
}

logcpm_matrix <- function(vectors) {
  genes <- sort(unique(unlist(lapply(vectors, names))))
  mat <- matrix(0, nrow = length(genes), ncol = length(vectors), dimnames = list(genes, names(vectors)))
  for (nm in names(vectors)) {
    v <- vectors[[nm]]
    mat[names(v), nm] <- as.numeric(v)
  }
  lib <- colSums(mat)
  lib[lib <= 0] <- 1
  log1p(t(t(mat) / lib * 1e6))
}

main <- function() {
  candidates <- read_candidates()
  pb <- build_pseudobulk()
  data(model_human_full, package = "progeny")
  progeny_net <- model_human_full
  progeny_net$gene <- canon_gene(progeny_net$gene)
  progeny_net <- progeny_net[, c("pathway", "gene", "weight")]
  colnames(progeny_net) <- c("source", "target", "mor")
  progeny_net$likelihood <- 1

  pathway_rows <- list()
  candidate_rows <- list()
  for (unit in unique(pb$meta$analysis_unit)) {
    keys <- names(pb$values)[startsWith(names(pb$values), paste0(unit, "||"))]
    vectors <- pb$values[keys]
    names(vectors) <- sub("^.*\\|\\|", "", keys)
    expr <- logcpm_matrix(vectors)
    act <- decoupleR::run_ulm(
      mat = expr,
      network = progeny_net,
      .source = source,
      .target = target,
      .mor = mor,
      minsize = 5
    )
    act <- as.data.frame(act)
    colnames(act)[colnames(act) == "condition"] <- "sample_id"
    meta_unit <- pb$meta[pb$meta$analysis_unit == unit, ]
    act <- merge(act, meta_unit, by = "sample_id", all.x = FALSE, all.y = FALSE)

    comparisons <- list()
    for (pathway in unique(act$source)) {
      sub <- act[act$source == pathway, ]
      case <- sub$score[sub$condition == "AD"]
      ctrl <- sub$score[sub$condition == "Control"]
      p <- if (length(case) >= 2 && length(ctrl) >= 2) suppressWarnings(t.test(case, ctrl)$p.value) else 1
      comparisons[[pathway]] <- data.frame(
        analysis_unit = unit,
        pathway = pathway,
        case_n_samples = length(case),
        control_n_samples = length(ctrl),
        case_mean = if (length(case)) mean(case) else NA_real_,
        control_mean = if (length(ctrl)) mean(ctrl) else NA_real_,
        progeny_delta_disease_vs_control = if (length(case) && length(ctrl)) mean(case) - mean(ctrl) else NA_real_,
        progeny_p_value = ifelse(is.na(p), 1, p),
        stringsAsFactors = FALSE
      )
    }
    comp <- do.call(rbind, comparisons)
    comp$progeny_fdr <- p.adjust(comp$progeny_p_value, method = "BH")
    comp$activity_status <- ifelse(comp$progeny_fdr < 0.05, "active_fdr_0.05",
      ifelse(comp$progeny_p_value < 0.05, "nominal_active", "not_significant"))
    pathway_rows[[unit]] <- comp

    unit_candidates <- candidates[candidates$analysis_unit == unit, ]
    for (i in seq_len(nrow(unit_candidates))) {
      gene <- unit_candidates$gene_symbol[[i]]
      gene_paths <- unique(progeny_net$source[progeny_net$target == gene])
      active <- comp$pathway[comp$pathway %in% gene_paths & comp$activity_status != "not_significant"]
      fdr_active <- comp$pathway[comp$pathway %in% gene_paths & comp$activity_status == "active_fdr_0.05"]
      tier <- if (length(fdr_active) > 0) "strong" else if (length(active) > 0) "moderate" else if (length(gene_paths) > 0) "weak" else "none"
      score <- if (tier == "strong") 1.0 else if (tier == "moderate") 0.6 else if (tier == "weak") 0.2 else 0.0
      candidate_rows[[length(candidate_rows) + 1]] <- data.frame(
        analysis_unit = unit,
        layer_type = unit_candidates$layer_type[[i]],
        layer_name = unit_candidates$layer_name[[i]],
        gene = gene,
        regulatory_pathway_support_tier = tier,
        active_regulon_count = 0,
        active_pathway_count = length(active),
        progeny_model_pathway_count = length(gene_paths),
        progeny_active_pathways = paste(active, collapse = ";"),
        regulatory_pathway_score = score,
        regulatory_pathway_note = "PROGENy pathway activity by decoupleR::run_ulm on YANG2022 sample-level pseudobulk",
        stringsAsFactors = FALSE
      )
    }
  }

  pathway_df <- do.call(rbind, pathway_rows)
  candidate_df <- do.call(rbind, candidate_rows)
  write.csv(pathway_df, file.path(out_dir, "progeny_pathway_activity.csv"), row.names = FALSE)
  write.csv(candidate_df, file.path(out_dir, "candidate_regulatory_pathway_support.csv"), row.names = FALSE)
  write.csv(data.frame(
    module = "06e_regulatory_pathway_activity",
    project = "decoupleR",
    status = "computed_progeny_ulm",
    note = "TF activity was not computed because a TF-target prior manifest is not registered; pathway activity was computed with PROGENy.",
    stringsAsFactors = FALSE
  ), file.path(out_dir, "decoupler_tf_activity.csv"), row.names = FALSE)
  cat(sprintf('{"project":"decoupleR/progeny","status":"computed_progeny_ulm","pathway_rows":%d,"candidate_rows":%d}\n', nrow(pathway_df), nrow(candidate_df)))
}

main()
