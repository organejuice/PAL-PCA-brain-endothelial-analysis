#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(hdWGCNA)
})

args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else args[[1]]
root <- normalizePath(file.path(dirname(script_path), "..", ".."), winslash = "/", mustWork = FALSE)
project <- normalizePath(file.path(root, ".."), winslash = "/", mustWork = FALSE)

candidate_path <- file.path(root, "05_intersection", "04_outputs", "refined_structure_cell_intersection.csv")
manifest_path <- file.path(root, "06_network", "01_inputs", "single_cell_input_manifest.csv")
out_dir <- file.path(root, "06_network", "04_outputs", "coexpression_modules")
tom_dir <- file.path(out_dir, "hdwgcna_tom")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)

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
    stringsAsFactors = FALSE
  )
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
  list(tmp = tmp, matrix = pick("matrix.mtx.gz"), features = pick("features.tsv.gz"), barcodes = pick("barcodes.tsv.gz"))
}

read_10x_tar <- function(tar_path) {
  paths <- untar_10x(tar_path)
  on.exit(unlink(paths$tmp, recursive = TRUE, force = TRUE), add = TRUE)
  mat <- Matrix::readMM(gzfile(paths$matrix))
  features <- read.delim(gzfile(paths$features), header = FALSE, stringsAsFactors = FALSE)
  barcodes <- read.delim(gzfile(paths$barcodes), header = FALSE, stringsAsFactors = FALSE)[[1]]
  gene_col <- if (ncol(features) >= 2) 2 else 1
  list(matrix = as(mat, "dgCMatrix"), genes = canon_gene(features[[gene_col]]), barcodes = as.character(barcodes))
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
    message(sprintf("hdWGCNA pseudobulk %s (%s, suffix %s)", basename(tar_files[[i]]), info$Sample, info$source_suffix))
    read <- read_10x_tar(tar_files[[i]])
    mat <- read$matrix
    full_barcodes <- paste0(read$barcodes, "_", info$source_suffix)
    sample_cells <- meta[meta$source_suffix == info$source_suffix, ]
    col_index <- seq_along(full_barcodes)
    names(col_index) <- full_barcodes
    sample_cells$matrix_col <- col_index[sample_cells$Cell]
    sample_cells <- sample_cells[!is.na(sample_cells$matrix_col), ]
    for (layer in names(cell_type_map)) {
      cols <- sample_cells$matrix_col[sample_cells$Cell_Type %in% cell_type_map[[layer]]]
      if (!length(cols)) next
      unit <- paste0("cell_layer:", layer)
      sample_id <- paste0("S", info$source_suffix, "_", gsub("[^A-Za-z0-9]+", "_", layer))
      values[[paste(unit, sample_id, sep = "||")]] <- collapse_counts_by_gene(mat, read$genes, as.integer(cols))
      sample_meta[[paste(unit, sample_id, sep = "||")]] <- data.frame(
        analysis_unit = unit,
        sample_id = sample_id,
        sample = info$Sample,
        condition = info$Treat,
        disease_binary = ifelse(info$Treat == "AD", 1, 0),
        region = info$Region,
        cell_count = length(cols),
        stringsAsFactors = FALSE
      )
    }
  }
  list(values = values, meta = do.call(rbind, sample_meta))
}

counts_matrix <- function(vectors) {
  genes <- sort(unique(unlist(lapply(vectors, names))))
  mat <- matrix(0, nrow = length(genes), ncol = length(vectors), dimnames = list(genes, names(vectors)))
  for (nm in names(vectors)) {
    v <- vectors[[nm]]
    mat[names(v), nm] <- as.numeric(v)
  }
  mat
}

logcpm_matrix <- function(counts) {
  lib <- colSums(counts)
  lib[lib <= 0] <- 1
  log1p(t(t(counts) / lib * 1e6))
}

choose_soft_power <- function(obj, wgcna_name) {
  powers <- c(1:10, 12, 14, 16)
  obj <- TestSoftPowers(obj, powers = powers, networkType = "signed", corFnc = "cor", wgcna_name = wgcna_name)
  tbl <- as.data.frame(GetPowerTable(obj, wgcna_name = wgcna_name))
  write.csv(tbl, file.path(out_dir, paste0("hdwgcna_soft_power_", wgcna_name, ".csv")), row.names = FALSE)
  r2_col <- intersect(c("SFT.R.sq", "SFT.R.sq."), colnames(tbl))[1]
  power_col <- intersect(c("Power", "power"), colnames(tbl))[1]
  if (!is.na(r2_col) && !is.na(power_col)) {
    ok <- tbl[[r2_col]] >= 0.8
    if (any(ok, na.rm = TRUE)) return(list(obj = obj, power = min(tbl[[power_col]][ok], na.rm = TRUE)))
    return(list(obj = obj, power = tbl[[power_col]][which.max(tbl[[r2_col]])]))
  }
  list(obj = obj, power = 6)
}

module_scores <- function(log_expr, modules, meta_unit) {
  out <- list()
  for (module in setdiff(unique(modules$module), "grey")) {
    genes <- intersect(modules$gene_name[modules$module == module], rownames(log_expr))
    if (length(genes) < 3) next
    x <- t(log_expr[genes, , drop = FALSE])
    score <- if (ncol(x) >= 2) {
      prcomp(x, center = TRUE, scale. = TRUE)$x[, 1]
    } else {
      as.numeric(scale(x[, 1]))
    }
    if (cor(score, meta_unit$disease_binary, use = "p") < 0) score <- -score
    case <- score[meta_unit$condition == "AD"]
    ctrl <- score[meta_unit$condition == "Control"]
    p <- if (length(case) >= 2 && length(ctrl) >= 2) suppressWarnings(t.test(case, ctrl)$p.value) else 1
    out[[module]] <- data.frame(
      module = module,
      module_gene_count = length(genes),
      module_trait_cor = suppressWarnings(cor(score, meta_unit$disease_binary, use = "p")),
      module_trait_p = ifelse(is.na(p), 1, p),
      stringsAsFactors = FALSE
    )
  }
  df <- if (length(out)) do.call(rbind, out) else data.frame()
  if (nrow(df)) df$module_trait_padj <- p.adjust(df$module_trait_p, method = "BH")
  df
}

main <- function() {
  candidates <- read_candidates()
  pb <- build_pseudobulk()
  candidate_out <- list()
  module_out <- list()
  for (unit in unique(pb$meta$analysis_unit)) {
    layer <- sub("^cell_layer:", "", unit)
    safe <- gsub("[^A-Za-z0-9]+", "_", layer)
    keys <- names(pb$values)[startsWith(names(pb$values), paste0(unit, "||"))]
    vectors <- pb$values[keys]
    names(vectors) <- sub("^.*\\|\\|", "", keys)
    meta_unit <- pb$meta[pb$meta$analysis_unit == unit, ]
    meta_unit <- meta_unit[match(names(vectors), meta_unit$sample_id), ]
    counts <- counts_matrix(vectors)
    log_expr <- logcpm_matrix(counts)
    keep <- rowSums(counts > 0) >= max(3, floor(ncol(counts) * 0.2))
    counts <- counts[keep, , drop = FALSE]
    log_expr <- log_expr[keep, , drop = FALSE]
    candidate_genes <- candidates$gene_symbol[candidates$analysis_unit == unit]
    vars <- apply(log_expr, 1, var)
    top <- names(sort(vars, decreasing = TRUE))[seq_len(min(1200, length(vars)))]
    features <- unique(c(intersect(candidate_genes, rownames(counts)), top))
    features <- features[features %in% rownames(counts)]
    if (ncol(counts) < 8 || length(features) < 100) {
      next
    }
    message(sprintf("hdWGCNA network %s: %d samples, %d features", layer, ncol(counts), length(features)))
    obj <- CreateSeuratObject(counts = round(counts[features, , drop = FALSE]), meta.data = data.frame(
      group = "all",
      disease_binary = meta_unit$disease_binary,
      condition = meta_unit$condition,
      row.names = meta_unit$sample_id
    ))
    obj <- NormalizeData(obj, verbose = FALSE)
    VariableFeatures(obj) <- features
    obj <- ScaleData(obj, features = features, verbose = FALSE)
    obj <- SetupForWGCNA(obj, wgcna_name = safe, features = features)
    obj <- SetDatExpr(obj, group_name = "all", group.by = "group", use_metacells = FALSE, wgcna_name = safe)
    chosen <- choose_soft_power(obj, safe)
    obj <- chosen$obj
    obj <- ConstructNetwork(
      obj,
      soft_power = chosen$power,
      minModuleSize = max(20, floor(length(features) * 0.015)),
      deepSplit = 2,
      mergeCutHeight = 0.25,
      tom_outdir = tom_dir,
      tom_name = safe,
      overwrite_tom = TRUE,
      wgcna_name = safe
    )
    modules <- as.data.frame(GetModules(obj, wgcna_name = safe))
    modules$analysis_unit <- unit
    modules$soft_power <- chosen$power
    module_stats <- module_scores(log_expr[features, , drop = FALSE], modules, meta_unit)
    if (nrow(module_stats)) {
      module_stats$analysis_unit <- unit
      module_stats$soft_power <- chosen$power
      module_out[[unit]] <- module_stats
    }
    unit_candidates <- candidates[candidates$analysis_unit == unit, ]
    for (i in seq_len(nrow(unit_candidates))) {
      gene <- unit_candidates$gene_symbol[[i]]
      mod <- as.character(modules$module[match(gene, modules$gene_name)])
      if (!length(mod) || is.na(mod)) mod <- ""
      stat <- if (nrow(module_stats) && length(mod) == 1 && nzchar(mod)) module_stats[module_stats$module == mod, ] else data.frame()
      kme <- NA_real_
      if (nrow(stat) == 1 && mod != "grey") {
        genes <- intersect(modules$gene_name[modules$module == mod], rownames(log_expr))
        if (gene %in% rownames(log_expr) && length(genes) >= 3) {
          x <- t(log_expr[genes, , drop = FALSE])
          eig <- prcomp(x, center = TRUE, scale. = TRUE)$x[, 1]
          kme <- suppressWarnings(cor(as.numeric(log_expr[gene, colnames(counts)]), eig, use = "p"))
        }
      }
      trait_p <- if (nrow(stat) == 1) stat$module_trait_p else 1
      trait_padj <- if (nrow(stat) == 1) stat$module_trait_padj else 1
      tier <- if (nrow(stat) == 1 && trait_padj < 0.05 && !is.na(kme) && abs(kme) >= 0.5) {
        "strong"
      } else if (nrow(stat) == 1 && (trait_p < 0.05 || (!is.na(kme) && abs(kme) >= 0.5))) {
        "moderate"
      } else if (nzchar(mod) && mod != "grey") {
        "weak"
      } else {
        "none"
      }
      candidate_out[[length(candidate_out) + 1]] <- data.frame(
        analysis_unit = unit,
        layer_type = unit_candidates$layer_type[[i]],
        layer_name = unit_candidates$layer_name[[i]],
        gene = gene,
        hdwgcna_module_id = mod,
        hdwgcna_soft_power = chosen$power,
        hdwgcna_kME = kme,
        hdwgcna_module_trait_p = trait_p,
        hdwgcna_module_trait_padj = trait_padj,
        hdwgcna_support_tier = tier,
        hdwgcna_status = "computed_pseudobulk_hdwgcna",
        stringsAsFactors = FALSE
      )
    }
  }
  candidate_df <- if (length(candidate_out)) do.call(rbind, candidate_out) else data.frame()
  module_df <- if (length(module_out)) do.call(rbind, module_out) else data.frame()
  write.csv(candidate_df, file.path(out_dir, "hdwgcna_candidate_module_support.csv"), row.names = FALSE)
  write.csv(module_df, file.path(out_dir, "hdwgcna_module_trait_support.csv"), row.names = FALSE)
  cat(sprintf('{"project":"hdWGCNA","status":"computed_pseudobulk_hdwgcna","candidate_rows":%d,"module_rows":%d}\n', nrow(candidate_df), nrow(module_df)))
}

main()
