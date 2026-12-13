# Helper functions for dsAPA identification with PASTA.
#
# Key output columns in the dsAPA CSV (filenames still contain DEAPA):
#   polyA_ID  : unique pA site ID (gene_symbol_only, e.g. FTH1.1) — one row per pA site test
#   gene_id   : parent gene symbol (e.g. FTH1)
#   target    : spatial layer tested (one-vs-other contrast)
#   Estimate  : effect size on PASTA residual; padj from Bonferroni-like correction
#
# h5ad reader: prefers hdf5r (no conda) over zellkonverter for HiGAT export compatibility.

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}


#' Compute per-pA usage fraction within selected cells.
percentage.usage <- function(object,
                             assay = "polyA",
                             cells,
                             features,
                             gene.names = "gene_id") {
  df <- data.frame(peak = features)
  meta <- object[[assay]]@meta.features
  df$symbol <- meta[features, gene.names]
  df$counts1 <- rowSums(object[[assay]]@counts[df$peak, cells, drop = FALSE])
  sum1 <- aggregate(df$counts1, by = list(gene = df$symbol), FUN = sum)
  colnames(sum1) <- c("symbol", "sum")
  df <- merge(df, sum1, by = "symbol")
  df$frac <- df$counts1 / df$sum
  rownames(df) <- df$peak
  df <- df[features, , drop = FALSE]
  df$frac[df$sum == 0] <- 0
  v <- as.vector(df$frac)
  names(v) <- features
  return(v)
}


#' One-vs-other dsAPA test on PASTA residual matrix (linear model on scale.data).
FindDifferentialPolyA_revise <- function(object,
                                         assay = "polyA",
                                         ident.1,
                                         ident.2,
                                         features = NULL,
                                         covariates = NULL,
                                         gene.names = "gene_id") {
  if (dim(LayerData(object, layer = "scale.data", assay = assay))[1] == 0) {
    stop("No features found in scale.data. Run CalcPolyAResiduals before dsAPA analysis.")
  }

  if (!(gene.names %in% colnames(object[[assay]][[]]))) {
    stop("gene.names column not found in polyA meta.features.")
  }

  if (!(ident.1 %in% unique(Idents(object)))) {
    stop("ident.1 not found in object identities.")
  }

  df <- data.frame(ident = Idents(object))

  if (!is.null(covariates)) {
    for (i in seq_along(covariates)) {
      if (is.na(match(covariates[[i]], colnames(object[[]])))) {
        stop("Covariate not found in metadata: ", covariates[[i]])
      }
      df[, i + 1] <- object[[]][, match(covariates[[i]], colnames(object[[]]))]
    }
    colnames(df) <- c("ident", covariates)
  }

  features <- features %||% rownames(object[[assay]]@scale.data)
  r.matrix <- object[[assay]]@scale.data
  df$ident <- relevel(df$ident, ref = ident.2)

  sub <- subset(df, ident %in% c(ident.1, ident.2))
  r.matrix.sub <- r.matrix[features, rownames(sub), drop = FALSE]

  all.models <- lapply(
    X = seq_len(nrow(r.matrix.sub)),
    FUN = function(i) {
      sub$residuals <- as.numeric(r.matrix.sub[i, ])
      model <- lm(residuals ~ ., data = sub)
      to_return <- data.frame(summary(model)$coefficients)
      to_return$coefficient <- rownames(to_return)
      colnames(to_return) <- c("Estimate", "std_error", "t", "p.value", "coefficient")
      to_return$peak <- rownames(r.matrix.sub)[i]
      return(to_return)
    }
  )

  results <- do.call(rbind, all.models)
  main.effects <- results[grep("ident", results$coefficient), ]

  gene.idx <- match(gene.names, colnames(object[[assay]][[]]))
  main.effects$symbol <- object[[assay]][[]][main.effects$peak, gene.idx]

  features.all.genes <- rownames(object[[assay]][[]][
    object[[assay]][[]][[gene.names]] %in% unique(main.effects$symbol),
  ])
  features.all.genes <- intersect(features.all.genes, rownames(LayerData(object[[assay]], layer = "scale.data")))

  percent.1 <- percentage.usage(
    object,
    assay = assay,
    cells = WhichCells(object, idents = ident.1),
    features = features.all.genes,
    gene.names = gene.names
  )
  main.effects$percent.1 <- percent.1[main.effects$peak]

  percent.2 <- percentage.usage(
    object,
    assay = assay,
    cells = WhichCells(object, idents = ident.2),
    features = features.all.genes,
    gene.names = gene.names
  )
  main.effects$percent.2 <- percent.2[main.effects$peak]

  main.effects$padj <- main.effects$p.value * nrow(object[[assay]]@scale.data)
  main.effects$padj[main.effects$padj > 1] <- 1

  rownames(main.effects) <- main.effects$peak
  colnames(main.effects)[colnames(main.effects) == "symbol"] <- "gene_id"
  main.effects.return <- main.effects[, c("Estimate", "p.value", "padj", "percent.1", "percent.2", "gene_id")]

  # peak (polyA assay rowname) becomes polyA_ID in the exported CSV
  main.effects.return <- main.effects %>%
    tibble::rownames_to_column("polyA_ID") %>%
    dplyr::select(polyA_ID, Estimate, p.value, padj, percent.1, percent.2, gene_id) %>%
    dplyr::arrange(gene_id, polyA_ID, Estimate, p.value, padj, percent.1, percent.2)

  main.effects.return <- main.effects.return[with(main.effects.return, order(padj, -Estimate)), ]
  return(main.effects.return)
}


#' Extract HiGAT-retained spot barcodes from exported h5ad.
#' Uses hdf5r when available (reads obs/high_confidence without conda/basilisk).
get_filtered_barcodes_from_h5ad <- function(higat_h5ad_path,
                                            confidence_col = c("auto", "spot_status", "high_confidence")) {
  confidence_col <- match.arg(confidence_col)

  read_obs_from_h5ad_hdf5r <- function(path, confidence_col) {
    if (!requireNamespace("hdf5r", quietly = TRUE)) {
      stop("Please install R package 'hdf5r' to read HiGAT h5ad without conda.")
    }
    path <- normalizePath(path, winslash = "/", mustWork = FALSE)
    if (!file.exists(path)) {
      stop("HiGAT h5ad not found (absolute path): ", path)
    }
    f <- hdf5r::H5File$new(path, mode = "r")
    on.exit(f$close_all(), add = TRUE)
    obs <- f[["obs"]]
    barcodes <- obs[["_index"]]$read()
    obs_names <- obs$names
    keep <- get_keep_mask(obs_names, obs, confidence_col)
    list(barcodes = barcodes, keep = keep)
  }

  read_obs_column <- function(obs, col_name) {
    # h5ad categorical columns are stored as H5Group(categories, codes), not plain datasets
    obj <- obs[[col_name]]
    if (inherits(obj, "H5D")) {
      return(obj$read())
    }
    if (inherits(obj, "H5Group") && all(c("categories", "codes") %in% obj$names)) {
      categories <- obj[["categories"]]$read()
      codes <- obj[["codes"]]$read()
      return(categories[codes + 1])
    }
    stop("Unsupported h5ad column format: ", col_name)
  }

  get_keep_mask <- function(obs_names, obs, confidence_col) {
    if (confidence_col == "auto") {
      if ("high_confidence" %in% obs_names) {
        hc <- read_obs_column(obs, "high_confidence")
        return(hc %in% c(TRUE, "True", "true", 1))
      }
      if ("spot_status" %in% obs_names) {
        status <- read_obs_column(obs, "spot_status")
        return(status == "High Confidence")
      }
      stop("Cannot find spot_status or high_confidence in HiGAT h5ad colData.")
    }
    if (confidence_col == "spot_status") {
      status <- read_obs_column(obs, "spot_status")
      return(status == "High Confidence")
    }
    hc <- read_obs_column(obs, "high_confidence")
    hc %in% c(TRUE, "True", "true", 1)
  }

  if (requireNamespace("hdf5r", quietly = TRUE)) {
    h5_obj <- read_obs_from_h5ad_hdf5r(higat_h5ad_path, confidence_col)
    barcodes <- h5_obj$barcodes[h5_obj$keep]
    barcodes <- sub("-1$", "", barcodes)
    return(unique(barcodes))
  }

  if (!requireNamespace("zellkonverter", quietly = TRUE)) {
    stop("Please install 'hdf5r' or Bioconductor package 'zellkonverter'.")
  }

  seu_filter <- zellkonverter::readH5AD(higat_h5ad_path)
  obs <- SummarizedExperiment::colData(seu_filter)

  if (confidence_col == "auto") {
    if ("spot_status" %in% colnames(obs)) {
      keep <- obs$spot_status == "High Confidence"
    } else if ("high_confidence" %in% colnames(obs)) {
      keep <- obs$high_confidence %in% c(TRUE, "True", "true", 1)
    } else {
      stop("Cannot find spot_status or high_confidence in HiGAT h5ad colData.")
    }
  } else if (confidence_col == "spot_status") {
    keep <- obs$spot_status == "High Confidence"
  } else {
    keep <- obs$high_confidence %in% c(TRUE, "True", "true", 1)
  }

  barcodes <- colnames(seu_filter)[keep]
  barcodes <- sub("-1$", "", barcodes)
  unique(barcodes)
}


#' Subset a PASTA-ready Seurat object to HiGAT-retained spots.
subset_seurat_by_higat_filter <- function(seurat_obj, filtered_barcodes) {
  matched <- colnames(seurat_obj) %in% filtered_barcodes
  if (sum(matched) == 0) {
    stop("No overlapping barcodes between Seurat object and HiGAT-filtered h5ad.")
  }
  cat(
    "HiGAT filtering: kept", sum(matched), "of", ncol(seurat_obj),
    "spots (removed", ncol(seurat_obj) - sum(matched), ").\n"
  )
  seurat_obj[, matched]
}


#' Run one-vs-other dsAPA for each region/layer condition.
run_deapa_one_vs_other <- function(seurat_obj,
                                   group_col = "condition",
                                   assay = "polyA",
                                   gene.names = "gene_id",
                                   padj_cutoff = 0.05,
                                   save_all = TRUE) {
  unique_conditions <- sort(na.exclude(unique(seurat_obj[[group_col, drop = TRUE]])))

  deapa_sig_list <- list()
  deapa_all_list <- list()

  for (current_condition in unique_conditions) {
    cat("Running dsAPA:", current_condition, "vs other\n")

    seurat_obj$temp_condition <- ifelse(
      seurat_obj[[group_col, drop = TRUE]] == current_condition,
      current_condition,
      "other"
    )
    Idents(seurat_obj) <- seurat_obj$temp_condition

    deapa <- FindDifferentialPolyA_revise(
      object = seurat_obj,
      assay = assay,
      ident.1 = current_condition,
      ident.2 = "other",
      gene.names = gene.names
    )

    deapa$target <- current_condition
    if (save_all) {
      deapa_all_list[[current_condition]] <- deapa
    }

    deapa_sig <- deapa %>% dplyr::filter(padj < padj_cutoff)
    deapa_sig$target <- current_condition
    deapa_sig_list[[current_condition]] <- deapa_sig
  }

  deapa_sig_df <- dplyr::bind_rows(deapa_sig_list)
  deapa_all_df <- if (save_all) dplyr::bind_rows(deapa_all_list) else NULL

  deapa_sig_df <- deapa_sig_df %>%
    dplyr::mutate(Regulation = ifelse(Estimate > 0, "Up", "Down")) %>%
    dplyr::arrange(padj)

  list(
    deapa_sig = deapa_sig_df,
    deapa_all = deapa_all_df,
    n_sig = nrow(deapa_sig_df),
    n_sig_pa = length(unique(deapa_sig_df$polyA_ID)),
    n_sig_gene = length(unique(deapa_sig_df$gene_id))
  )
}


#' Parse simple --key value CLI args (no extra R packages).
#' Flags without a following value become TRUE.
parse_cli_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    tok <- args[[i]]
    if (!startsWith(tok, "--")) {
      stop("Unexpected argument (expected --key): ", tok)
    }
    key <- sub("^--", "", tok)
    if (i == length(args) || startsWith(args[[i + 1L]], "--")) {
      out[[key]] <- TRUE
      i <- i + 1L
    } else {
      out[[key]] <- args[[i + 1L]]
      i <- i + 2L
    }
  }
  out
}


cli_get <- function(cli, key, default = NULL) {
  if (!is.null(cli[[key]])) cli[[key]] else default
}


cli_flag <- function(cli, key, default = FALSE) {
  if (is.null(cli[[key]])) {
    return(default)
  }
  val <- cli[[key]]
  if (isTRUE(val)) {
    return(TRUE)
  }
  tolower(as.character(val)) %in% c("true", "t", "1", "yes", "y")
}
