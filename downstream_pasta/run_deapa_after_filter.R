#!/usr/bin/env Rscript
# HiGAT-APA Step 3 (R): DEAPA identification on HiGAT-filtered spots.
#
# Pipeline role
# ---------------
#   Input 1: {dataset}_HiGAT.h5ad from Step 1 (run_higat_apa.py)
#   Input 2: {dataset}_seu_pasta_residuals.rds from Step 2 (prepare_seurat_pasta.R)
#   Output : {dataset}_DEAPA_filter.filtered_metrics_summary.csv (padj < cutoff), {dataset}_DEAPA_all.filtered_metrics_summary.csv
#
# Analysis: for each spatial layer (condition), run one-vs-other DEAPA test on
# PASTA residual matrix (polyA scale.data) using spots retained by HiGAT filtering.
#
# Condensed from GAT_PASTA_DLPFC73.Rmd core DEAPA logic.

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
  # RStudio / interactive run: infer script directory when --file= is unavailable
  for (i in rev(seq_along(sys.frames()))) {
    ofile <- sys.frames()[[i]]$ofile
    if (!is.null(ofile) && nzchar(ofile)) {
      return(dirname(normalizePath(ofile, winslash = "/")))
    }
  }
  if (file.exists("pasta_utils.R")) {
    return(normalizePath(getwd(), winslash = "/"))
  }
  if (file.exists(file.path("downstream_pasta", "pasta_utils.R"))) {
    return(normalizePath(file.path(getwd(), "downstream_pasta"), winslash = "/"))
  }
  normalizePath(getwd(), winslash = "/")
})
setwd(script_dir)
source(file.path(script_dir, "pasta_utils.R"))


# -------------------------- defaults (overridable via CLI) --------------------------
# Example:
#   Rscript --vanilla run_deapa_after_filter.R \
#     --dataset DLPFC_151673 \
#     --higat-h5ad ../output/random_noise_0/DLPFC_151673/DLPFC_151673_HiGAT.h5ad \
#     --seurat-rds data/DLPFC_151673_seu_pasta_residuals.rds \
#     --output-dir output/DLPFC_151673 \
#     --padj 0.05 --group-col condition
cli <- parse_cli_args()

dataset <- cli_get(cli, "dataset", "DLPFC_151673")

higat_h5ad_path <- cli_get(
  cli, "higat-h5ad",
  file.path(script_dir, "..", "output", "random_noise_0", dataset, paste0(dataset, "_HiGAT.h5ad"))
)
higat_h5ad_path <- normalizePath(higat_h5ad_path, winslash = "/", mustWork = FALSE)

seurat_rds_path <- cli_get(
  cli, "seurat-rds",
  file.path(script_dir, "data", paste0(dataset, "_seu_pasta_residuals.rds"))
)
seurat_rds_path <- normalizePath(seurat_rds_path, winslash = "/", mustWork = FALSE)

output_dir <- cli_get(cli, "output-dir", file.path(script_dir, "output", dataset))
padj_cutoff <- as.numeric(cli_get(cli, "padj", 0.05))
group_col <- cli_get(cli, "group-col", "condition")
gene.names <- cli_get(cli, "gene-names", "gene_id")
compute_residuals_if_missing <- cli_flag(cli, "compute-residuals-if-missing", FALSE)
# ----------------------------------------------------------------------


dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== HiGAT-APA DEAPA analysis ===\n")
cat("Dataset:", dataset, "\n")
cat("HiGAT h5ad:", higat_h5ad_path, "\n")
cat("Seurat RDS:", seurat_rds_path, "\n")

if (!file.exists(higat_h5ad_path)) {
  stop(
    "HiGAT h5ad not found: ", higat_h5ad_path, "\n",
    "Save HiGAT results with save_h5ad='T' in run_higat_apa.py ",
    "or update higat_h5ad_path. Current script_dir: ", script_dir
  )
}
if (!file.exists(seurat_rds_path)) {
  stop(
    "Seurat RDS not found: ", seurat_rds_path, "\n",
    "Run prepare_seurat_pasta.R first. Current script_dir: ", script_dir
  )
}

# --- Bridge Python -> R: read HiGAT-retained spot barcodes from h5ad ---
filtered_barcodes <- get_filtered_barcodes_from_h5ad(
  higat_h5ad_path,
  confidence_col = "auto"
)
cat("HiGAT retained spots:", length(filtered_barcodes), "\n")

seu <- readRDS(seurat_rds_path)
DefaultAssay(seu) <- "polyA"
colnames(seu) <- sub("-1$", "", colnames(seu))

if (compute_residuals_if_missing &&
    dim(LayerData(seu, layer = "scale.data", assay = "polyA"))[1] == 0) {
  cat("scale.data missing; running CalcPolyAResiduals ...\n")
  seu <- CalcPolyAResiduals(
    object = seu,
    assay = "polyA",
    gene.names = gene.names,
    do.center = TRUE,
    do.scale = TRUE,
    verbose = TRUE
  )
}

seu_filtered <- subset_seurat_by_higat_filter(seu, filtered_barcodes)
Idents(seu_filtered) <- seu_filtered[[group_col, drop = TRUE]]

# --- One-vs-other DEAPA for each layer/region ---
deapa_res <- run_deapa_one_vs_other(
  seurat_obj = seu_filtered,
  group_col = group_col,
  assay = "polyA",
  gene.names = gene.names,
  padj_cutoff = padj_cutoff,
  save_all = TRUE
)

# Significant DEAPA table (padj < cutoff); paper terminology below
DEAPA_sig <- deapa_res$deapa_sig
n_deapa_rows <- nrow(DEAPA_sig)
n_dsapa <- length(unique(DEAPA_sig$polyA_ID))       # dsAPA: deduplicated significant PA sites
n_dsapa_gene <- length(unique(DEAPA_sig$gene_id))   # dsAPA gene: deduplicated significant genes

cat("\n=== DEAPA summary (HiGAT-filtered spots) ===\n")
cat(
  "HiGAT retained spots:", length(filtered_barcodes),
  "| Seurat spots after subset:", ncol(seu_filtered), "\n"
)
print(paste0(
  dataset, " 数据上 padj<", padj_cutoff, " 时，",
  "DEAPA 条目数=", n_deapa_rows,
  ", dsAPA=", n_dsapa,
  ", dsAPA gene=", n_dsapa_gene
))
cat(
  "Equivalent: padj <", padj_cutoff,
  "-> DEAPA rows =", n_deapa_rows,
  "| dsAPA (unique polyA_ID) =", n_dsapa,
  "| dsAPA gene (unique gene_id) =", n_dsapa_gene, "\n"
)

# Per-layer (target) breakdown of dsAPA / dsAPA gene
if (n_deapa_rows > 0) {
  layer_summary <- DEAPA_sig %>%
    dplyr::group_by(target) %>%
    dplyr::summarise(
      DEAPA_rows = dplyr::n(),
      dsAPA = dplyr::n_distinct(polyA_ID),
      dsAPA_gene = dplyr::n_distinct(gene_id),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(DEAPA_rows))
  cat("\n--- Per-layer dsAPA (one-vs-other DEAPA) ---\n")
  print(as.data.frame(layer_summary))
} else {
  cat("\nNo significant DEAPA at padj <", padj_cutoff, "\n")
}

out_sig <- file.path(output_dir, paste0(dataset, "_DEAPA_filter.csv"))
out_all <- file.path(output_dir, paste0(dataset, "_DEAPA_all.csv"))
write.csv(DEAPA_sig, out_sig, row.names = FALSE)
write.csv(deapa_res$deapa_all, out_all, row.names = FALSE)

cat("\nSaved:", out_sig, "\n")
cat("Saved:", out_all, "\n")
cat("Done.\n")
