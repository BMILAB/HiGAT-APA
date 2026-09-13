#!/usr/bin/env Rscript
# HiGAT-APA Step 2 (R): build Seurat object with polyA assay and PASTA residuals.
#
# Pipeline role
# ---------------
#   Input  : spot metadata + PA count matrix (RDS or CSV)
#   Output : {dataset}_seu_pasta_residuals.rds  ->  used by Step 3 (run_deapa_after_filter.R)
#
# Steps:
#   1. Load PA counts and annotation (movAPA-style RDS or exported CSV pair)
#   2. Keep genes with >= min_pa_sites_per_gene PA sites (required for APA testing)
#   3. Build Seurat polyA assay; run CalcPolyAResiduals() for DEAPA-ready scale.data
#
# ID convention (important for DEAPA output):
#   gene_id  : gene symbol (gene_to_symbol) — used for grouping and DEAPA gene_id column
#   PA_id    : unique PA site label (gene_symbol_only, e.g. FTH1.1) — becomes polyA_ID in DEAPA
#   tx_id    : internal movAPA row name (e.g. M17875) — used only for merging counts + anno
#
# Condensed from GAT_PASTA_DLPFC73.Rmd (sections 1.1-2.1).

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(Seurat)
  library(PASTA)
})

script_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 0) stop("no --file")
  dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/"))
}, error = function(e) {
  getwd()
})
setwd(script_dir)
source(file.path(script_dir, "pasta_utils.R"))


# -------------------------- defaults (overridable via CLI) --------------------------
# Example:
#   Rscript --vanilla prepare_seurat_pasta.R \
#     --dataset DLPFC_151673 \
#     --metadata ../examples/DLPFC_151673/DLPFC_151673_metadata.tsv \
#     --pa-rds ../examples/DLPFC_151673/DLPFC_151673_anno_3utr.rds \
#     --output-rds data/DLPFC_151673_seu_pasta_residuals.rds
cli <- parse_cli_args()

dataset <- cli_get(cli, "dataset", "DLPFC_151673")

# Demo inputs live under examples/{dataset}/ (next to downstream_pasta/)
example_dir <- normalizePath(
  file.path(script_dir, "..", "examples", dataset),
  winslash = "/",
  mustWork = FALSE
)

gene_h5_path <- cli_get(cli, "gene-h5", NA)
if (is.character(gene_h5_path) && (gene_h5_path == "NA" || !nzchar(gene_h5_path))) {
  gene_h5_path <- NA
}

metadata_path <- cli_get(
  cli, "metadata",
  file.path(example_dir, paste0(dataset, "_metadata.tsv"))
)

pa_rds_path <- cli_get(
  cli, "pa-rds",
  file.path(example_dir, paste0(dataset, "_anno_3utr.rds"))
)
if (is.character(pa_rds_path) && (pa_rds_path == "NA" || !nzchar(pa_rds_path))) {
  pa_rds_path <- NA
}

pa_count_csv <- cli_get(cli, "pa-count-csv", NA)
pa_metadata_csv <- cli_get(cli, "pa-metadata-csv", NA)
if (is.character(pa_count_csv) && (pa_count_csv == "NA" || !nzchar(pa_count_csv))) {
  pa_count_csv <- NA
}
if (is.character(pa_metadata_csv) && (pa_metadata_csv == "NA" || !nzchar(pa_metadata_csv))) {
  pa_metadata_csv <- NA
}

output_rds_path <- cli_get(
  cli, "output-rds",
  file.path("data", paste0(dataset, "_seu_pasta_residuals.rds"))
)
gene_names_col <- cli_get(cli, "gene-names", "gene_id")
min_pa_sites_per_gene <- as.integer(cli_get(cli, "min-pa-sites", 2))
# ----------------------------------------------------------------------


read_spot_metadata <- function(metadata_path) {
  # Accept DLPFC-style (barcode/layer_guess) or generic (sample_id/condition) column names
  meta <- read.csv(metadata_path, sep = "\t", stringsAsFactors = FALSE)
  if (all(c("row", "col", "barcode", "layer_guess") %in% colnames(meta))) {
    samples <- meta[, c("row", "col", "barcode", "layer_guess")]
    colnames(samples) <- c("row", "col", "sample_id", "condition")
  } else if (all(c("row", "col", "sample_id", "condition") %in% colnames(meta))) {
    samples <- meta[, c("row", "col", "sample_id", "condition")]
  } else {
    stop("metadata must contain row/col/barcode/layer_guess or row/col/sample_id/condition.")
  }
  samples$sample_id <- sub("-1$", "", samples$sample_id)
  samples
}


build_pa_matrix_from_rds <- function(pa_rds_path, min_pa_sites_per_gene = 2) {
  # Load movAPA PACdataset: counts (PA sites x spots) + anno metadata
  pa_obj <- readRDS(pa_rds_path)
  pa_count <- as.data.frame(as.matrix(pa_obj@counts))
  anno <- pa_obj@anno

  # gene_id for gene-level grouping; prefer gene_to_symbol over gene_symbol_only
  if ("gene_to_symbol" %in% colnames(anno)) {
    anno$gene_id <- anno$gene_to_symbol
  } else if ("gene" %in% colnames(anno)) {
    anno$gene_id <- as.character(anno$gene)
  } else if ("gene_symbol_only" %in% colnames(anno)) {
    anno$gene_id <- anno$gene_symbol_only
  } else {
    stop("PA annotation RDS must contain gene_to_symbol, gene, or gene_symbol_only column.")
  }

  pa_gene_map <- anno[, c("gene_id", "chr", "coord", "strand"), drop = FALSE]
  pa_gene_map <- tibble::rownames_to_column(pa_gene_map, var = "tx_id")
  # PA site row ID for Seurat feature names / DEAPA polyA_ID column
  # Use gene_symbol_only (e.g. FTH1.1) when available; else fall back to anno rownames (M17875)
  if ("gene_symbol_only" %in% colnames(anno)) {
    pa_gene_map$PA_id <- anno$gene_symbol_only
  } else {
    pa_gene_map$PA_id <- rownames(anno)
  }

  pa_count <- tibble::rownames_to_column(pa_count, var = "tx_id")
  pa_count_combine <- merge(pa_count, pa_gene_map, by = "tx_id") %>%
    dplyr::select(gene_id, tx_id, PA_id, chr, coord, strand, dplyr::everything())

  cts <- pa_count_combine %>%
    group_by(gene_id) %>%
    # DEAPA requires genes with multiple PA isoforms (APA switching)
    filter(n_distinct(PA_id) >= min_pa_sites_per_gene) %>%
    ungroup()

  cts_mat <- as.matrix(cts[, -c(1:6)])
  rownames(cts_mat) <- cts$PA_id
  meta_features <- as.data.frame(cts[, c("gene_id", "chr", "coord", "strand")])
  rownames(meta_features) <- cts$PA_id

  list(counts = cts_mat, meta_features = meta_features)
}


build_pa_matrix_from_csv <- function(pa_count_csv, pa_metadata_csv, min_pa_sites_per_gene = 2) {
  pa_count <- read.csv(pa_count_csv, check.names = FALSE)
  pa_gene_map <- read.csv(pa_metadata_csv, check.names = FALSE)

  if (!("tx_id" %in% colnames(pa_count))) {
    pa_count <- tibble::column_to_rownames(pa_count, var = colnames(pa_count)[1])
    pa_count <- tibble::rownames_to_column(pa_count, var = "tx_id")
  }

  if ("gene_symbol_only" %in% colnames(pa_gene_map) && !("gene_id" %in% colnames(pa_gene_map))) {
    pa_gene_map$gene_id <- pa_gene_map$gene_symbol_only
  }

  pa_count_combine <- merge(pa_count, pa_gene_map, by = "tx_id") %>%
    dplyr::select(gene_id, tx_id, PA_id, chr, coord, strand, dplyr::everything())

  cts <- pa_count_combine %>%
    group_by(gene_id) %>%
    # DEAPA requires genes with multiple PA isoforms (APA switching)
    filter(n_distinct(PA_id) >= min_pa_sites_per_gene) %>%
    ungroup()

  cts_mat <- as.matrix(cts[, -c(1:6)])
  rownames(cts_mat) <- cts$PA_id
  meta_features <- as.data.frame(cts[, c("gene_id", "chr", "coord", "strand")])
  rownames(meta_features) <- cts$PA_id

  list(counts = cts_mat, meta_features = meta_features)
}


build_seurat_with_pasta_residuals <- function(pa_counts,
                                              pa_meta_features,
                                              spot_metadata,
                                              gene_h5_path = NA,
                                              gene_names_col = "gene_id") {
  samples <- spot_metadata
  rownames(samples) <- samples$sample_id

  polyA_assay <- CreateAssayObject(counts = pa_counts, meta.data = samples)
  colnames(polyA_assay) <- sub("-1$", "", colnames(polyA_assay))

  if (!is.na(gene_h5_path) && nzchar(gene_h5_path)) {
    if (!requireNamespace("hdf5r", quietly = TRUE)) {
      stop("Install hdf5r to read 10X h5 gene counts.")
    }
    counts <- Seurat::Read10X_h5(filename = gene_h5_path)
    seu <- CreateSeuratObject(counts = counts)
    colnames(seu) <- sub("-1$", "", colnames(seu))
    seu <- AddMetaData(seu, metadata = samples)
    cells <- intersect(colnames(seu), colnames(polyA_assay))
    seu <- subset(seu, cells = cells)
    polyA_assay <- subset(polyA_assay, cells = cells)
    seu[["polyA"]] <- polyA_assay
  } else {
    common_cells <- intersect(colnames(polyA_assay), samples$sample_id)
    polyA_assay <- subset(polyA_assay, cells = common_cells)
    meta_sub <- samples[common_cells, , drop = FALSE]
    seu <- CreateSeuratObject(counts = polyA_assay@counts, meta.data = meta_sub)
    colnames(seu) <- sub("-1$", "", colnames(seu))
    seu[["polyA"]] <- polyA_assay
  }

  DefaultAssay(seu) <- "polyA"
  seu[["polyA"]]@meta.features <- pa_meta_features[rownames(seu[["polyA"]]), , drop = FALSE]
  Idents(seu) <- seu$condition

  # PASTA residuals stored in polyA assay scale.data; used by DEAPA linear models
  seu <- CalcPolyAResiduals(
    object = seu,
    assay = "polyA",
    gene.names = gene_names_col,
    do.center = TRUE,
    do.scale = TRUE,
    verbose = TRUE
  )

  seu
}


dir.create(dirname(output_rds_path), recursive = TRUE, showWarnings = FALSE)

cat("=== HiGAT-APA: prepare Seurat + PASTA residuals ===\n")
cat("Dataset:", dataset, "\n")

spot_metadata <- read_spot_metadata(metadata_path)

if (!is.na(pa_rds_path) && nzchar(pa_rds_path)) {
  cat("Loading PA matrix from RDS:", pa_rds_path, "\n")
  pa_obj <- build_pa_matrix_from_rds(pa_rds_path, min_pa_sites_per_gene)
} else if (!is.na(pa_count_csv) && !is.na(pa_metadata_csv)) {
  cat("Loading PA matrix from CSV files.\n")
  pa_obj <- build_pa_matrix_from_csv(pa_count_csv, pa_metadata_csv, min_pa_sites_per_gene)
} else {
  stop("Set pa_rds_path or both pa_count_csv and pa_metadata_csv.")
}

cat("PA matrix dim:", paste(dim(pa_obj$counts), collapse = " x "), "\n")

seu <- build_seurat_with_pasta_residuals(
  pa_counts = pa_obj$counts,
  pa_meta_features = pa_obj$meta_features,
  spot_metadata = spot_metadata,
  gene_h5_path = gene_h5_path,
  gene_names_col = gene_names_col
)

saveRDS(seu, output_rds_path)
cat("Saved Seurat object:", output_rds_path, "\n")
cat("Spots:", ncol(seu), " | PA sites:", nrow(seu[["polyA"]]), "\n")
cat("Done.\n")
