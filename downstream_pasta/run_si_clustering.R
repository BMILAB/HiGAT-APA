#!/usr/bin/env Rscript
# HiGAT-APA Step 4 (R): Switching Index (SI) matrix, k-means clustering, GO/KEGG.
#
# Condensed from GAT_PASTA_DLPFC73.Rmd sections:
#   ### * 4.2.2 对过滤后差异基因的长短分析
#   ### 4.2.3 * 对 DEAPA_2 基因的 Switching Index 聚类及功能关联
#
# Pipeline role
# ---------------
#   Input 1: {dataset}_DEAPA_filter.csv from Step 3
#   Input 2: {dataset}_seu_pasta_residuals.rds from Step 2
#   Input 3 (optional): {dataset}_HiGAT.h5ad to subset high-confidence spots
#   Output : SI matrix, cluster labels, trajectory/heatmap figures, GO/KEGG tables
#
# Example:
#   Rscript --vanilla run_si_clustering.R \
#     --dataset DLPFC_151673 \
#     --deapa-csv output/DLPFC_151673/DLPFC_151673_DEAPA_filter.csv \
#     --seurat-rds data/DLPFC_151673_seu_pasta_residuals.rds \
#     --higat-h5ad ../output/random_noise_0/DLPFC_151673/DLPFC_151673_HiGAT.h5ad \
#     --k 3 --output-dir output/DLPFC_151673/si_clustering

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(Seurat)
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

cli <- parse_cli_args()

dataset <- cli_get(cli, "dataset", "DLPFC_151673")
deapa_csv <- cli_get(
  cli, "deapa-csv",
  file.path(script_dir, "output", dataset, paste0(dataset, "_DEAPA_filter.csv"))
)
seurat_rds_path <- cli_get(
  cli, "seurat-rds",
  file.path(script_dir, "data", paste0(dataset, "_seu_pasta_residuals.rds"))
)
higat_h5ad_path <- cli_get(
  cli, "higat-h5ad",
  file.path(script_dir, "..", "output", "random_noise_0", dataset, paste0(dataset, "_HiGAT.h5ad"))
)
output_dir <- cli_get(
  cli, "output-dir",
  file.path(script_dir, "output", dataset, "si_clustering")
)
group_col <- cli_get(cli, "group-col", "condition")
n_cluster <- as.integer(cli_get(cli, "k", 3))
seed <- as.integer(cli_get(cli, "seed", 123))
go_top_n <- as.integer(cli_get(cli, "go-top-n", 10))
organism <- cli_get(cli, "organism", "hsa")
skip_enrich <- cli_flag(cli, "skip-enrich", FALSE)
subset_by_higat <- !cli_flag(cli, "no-higat-subset", FALSE)

deapa_csv <- normalizePath(deapa_csv, winslash = "/", mustWork = FALSE)
seurat_rds_path <- normalizePath(seurat_rds_path, winslash = "/", mustWork = FALSE)
higat_h5ad_path <- normalizePath(higat_h5ad_path, winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

cat("=== HiGAT-APA Step 4: SI clustering ===\n")
cat("Dataset:", dataset, "\n")
cat("DEAPA CSV:", deapa_csv, "\n")
cat("Seurat RDS:", seurat_rds_path, "\n")
cat("Output:", output_dir, "\n")

if (!file.exists(deapa_csv)) stop("DEAPA CSV not found: ", deapa_csv)
if (!file.exists(seurat_rds_path)) stop("Seurat RDS not found: ", seurat_rds_path)

DEAPA_2 <- read.csv(deapa_csv, stringsAsFactors = FALSE, check.names = FALSE)
if (!("gene_id" %in% colnames(DEAPA_2))) {
  stop("DEAPA CSV must contain a gene_id column.")
}
DEAPA_genes_2 <- unique(DEAPA_2$gene_id)
cat("DEAPA genes:", length(DEAPA_genes_2), "\n")

seu <- readRDS(seurat_rds_path)
DefaultAssay(seu) <- "polyA"
colnames(seu) <- sub("-1$", "", colnames(seu))

if (subset_by_higat && file.exists(higat_h5ad_path)) {
  cat("Subsetting Seurat by HiGAT high-confidence barcodes:", higat_h5ad_path, "\n")
  filtered_barcodes <- get_filtered_barcodes_from_h5ad(higat_h5ad_path, confidence_col = "auto")
  seu <- subset_seurat_by_higat_filter(seu, filtered_barcodes)
  cat("Spots after HiGAT subset:", ncol(seu), "\n")
} else if (subset_by_higat) {
  message("HiGAT h5ad not found; using all spots in Seurat object. Path: ", higat_h5ad_path)
}

if (!(group_col %in% colnames(seu[[]]))) {
  stop("group column '", group_col, "' not found in Seurat meta.data.")
}

# ----- residual matrix (same logic as Rmd 4.2.2) -----
get_scale_matrix <- function(object, assay = "polyA") {
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    mat <- tryCatch(
      as.matrix(SeuratObject::LayerData(object, layer = "scale.data", assay = assay)),
      error = function(e) NULL
    )
    if (!is.null(mat) && nrow(mat) > 0) return(mat)
  }
  mat <- tryCatch(
    as.matrix(GetAssayData(object, assay = assay, layer = "scale.data")),
    error = function(e) {
      as.matrix(GetAssayData(object, assay = assay, slot = "scale.data"))
    }
  )
  if (is.null(mat) || nrow(mat) == 0) {
    stop("polyA scale.data is empty. Run CalcPolyAResiduals in Step 2 first.")
  }
  mat
}

residual_matrix_422 <- get_scale_matrix(seu, assay = "polyA")
pa_meta_422 <- seu@assays$polyA@meta.features
sample_meta_422 <- seu@meta.data

if (!("gene_id" %in% colnames(pa_meta_422))) {
  stop("polyA meta.features must contain gene_id.")
}

residual_long_422 <- residual_matrix_422 %>%
  as.data.frame() %>%
  rownames_to_column("polyA_ID") %>%
  pivot_longer(-polyA_ID, names_to = "sample", values_to = "residual")

residual_long_422 <- residual_long_422 %>%
  left_join(
    pa_meta_422 %>% rownames_to_column("polyA_ID") %>% dplyr::select(polyA_ID, gene_id),
    by = "polyA_ID"
  ) %>%
  left_join(
    sample_meta_422 %>% rownames_to_column("sample") %>% dplyr::select(sample, !!sym(group_col)),
    by = "sample"
  ) %>%
  rename(condition = !!sym(group_col))

residual_clean_422 <- residual_long_422 %>% filter(!is.na(condition))
unique_conditions_422 <- sort(unique(as.character(residual_clean_422$condition)))
cat("Conditions:", paste(unique_conditions_422, collapse = ", "), "\n")

residual_by_condition_422 <- residual_clean_422 %>%
  group_by(polyA_ID, gene_id, condition) %>%
  summarise(mean_residual = mean(residual), n_cells = n(), .groups = "drop")

get_site_rank <- function(polyA_ID) {
  dplyr::case_when(
    !grepl("\\.", polyA_ID) ~ 0,
    TRUE ~ as.numeric(gsub(".*\\.", "", polyA_ID))
  )
}

compute_si_from_residual_change <- function(residual_change_df) {
  residual_change_df %>%
    mutate(site_rank = get_site_rank(polyA_ID)) %>%
    group_by(gene_id, target) %>%
    filter(n() >= 2) %>%
    arrange(site_rank, .by_group = TRUE) %>%
    summarise(
      n_total_sites = n(),
      proximal_residual_change = mean(residual_change[1:ceiling(n() / 2)]),
      distal_residual_change = mean(residual_change[(ceiling(n() / 2) + 1):n()]),
      switching_index_residual = proximal_residual_change - distal_residual_change,
      .groups = "drop"
    ) %>%
    mutate(
      trend_residual = case_when(
        switching_index_residual > 0 ~ "Shortening",
        switching_index_residual < 0 ~ "Lengthening",
        TRUE ~ "Stable"
      )
    )
}

# ----- one-vs-other residual change -> SI (Rmd 4.2.3) -----
residual_diff_list_423 <- list()
for (target_cond in unique_conditions_422) {
  target_res <- residual_by_condition_422 %>%
    filter(condition == !!target_cond) %>%
    .[, c("polyA_ID", "gene_id", "mean_residual")] %>%
    setNames(c("polyA_ID", "gene_id", "target_residual"))

  other_res <- residual_by_condition_422 %>%
    filter(condition != target_cond) %>%
    group_by(polyA_ID, gene_id) %>%
    summarise(other_residual = mean(mean_residual), .groups = "drop")

  residual_diff_list_423[[target_cond]] <- target_res %>%
    left_join(other_res, by = c("polyA_ID", "gene_id")) %>%
    mutate(residual_change = target_residual - other_residual, target = target_cond) %>%
    filter(!is.na(residual_change))
}
residual_change_all_423 <- bind_rows(residual_diff_list_423)

si_all <- compute_si_from_residual_change(residual_change_all_423)
si_DEAPA_all <- si_all %>% filter(gene_id %in% DEAPA_genes_2)

mat_si <- si_DEAPA_all %>%
  dplyr::select(gene_id, target, switching_index_residual) %>%
  pivot_wider(names_from = target, values_from = switching_index_residual, values_fill = 0)
cond_order <- sort(unique(si_DEAPA_all$target))
mat_si <- mat_si %>% dplyr::select(gene_id, any_of(cond_order))
si_matrix <- as.matrix(mat_si[, setdiff(names(mat_si), "gene_id")])
rownames(si_matrix) <- mat_si$gene_id

si_matrix <- si_matrix[apply(si_matrix, 1, function(x) sd(x, na.rm = TRUE) > 1e-8), , drop = FALSE]
write.csv(
  cbind(gene_id = rownames(si_matrix), as.data.frame(si_matrix)),
  file.path(output_dir, "tables", paste0(dataset, "_si_matrix.csv")),
  row.names = FALSE
)

if (nrow(si_matrix) < 4) {
  stop("Too few genes in SI matrix for clustering (need >= 4). n=", nrow(si_matrix))
}

si_scaled <- scale(si_matrix)
si_scaled[is.nan(si_scaled)] <- 0

set.seed(seed)
km_result <- kmeans(si_scaled, centers = n_cluster, nstart = 25)
cluster_id <- setNames(factor(paste0("Cluster_", km_result$cluster)), rownames(si_matrix))

cluster_tbl <- data.frame(
  gene_id = names(cluster_id),
  cluster = as.character(cluster_id),
  stringsAsFactors = FALSE
)
write.csv(
  cluster_tbl,
  file.path(output_dir, "tables", paste0(dataset, "_si_cluster_k", n_cluster, ".csv")),
  row.names = FALSE
)

cluster_pal <- c(
  "Cluster_1" = "#f06e6c",
  "Cluster_2" = "#5692cd",
  "Cluster_3" = "#4fb04b",
  "Cluster_4" = "#984EA3",
  "Cluster_5" = "#FF7F00"
)
cluster_pal <- cluster_pal[seq_len(min(length(cluster_pal), n_cluster))]
names(cluster_pal) <- paste0("Cluster_", seq_len(length(cluster_pal)))

df_si <- as.data.frame(si_matrix) %>%
  tibble::rownames_to_column("gene_id") %>%
  mutate(cluster = as.character(cluster_id[gene_id])) %>%
  pivot_longer(-c(gene_id, cluster), names_to = "condition", values_to = "si")
profile_si <- df_si %>%
  group_by(cluster, condition) %>%
  summarise(mean_si = mean(si, na.rm = TRUE), .groups = "drop")

cond_order_spatial <- c("Layer1", "Layer2", "Layer3", "Layer4", "Layer5", "Layer6", "WM")
cond_order_spatial <- intersect(cond_order_spatial, unique(profile_si$condition))
if (length(cond_order_spatial) == 0) {
  cond_order_spatial <- unique(profile_si$condition)
}

p_profile <- ggplot(profile_si, aes(x = condition, y = mean_si, colour = cluster, group = cluster)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  scale_x_discrete(limits = cond_order_spatial) +
  scale_colour_manual(values = cluster_pal, name = "Cluster") +
  labs(
    title = "Switching index change across different layer",
    x = " ", y = "Average Switching Index"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )
ggsave(
  file.path(output_dir, "figures", paste0(dataset, "_SI_cluster_profiles.png")),
  p_profile, width = 5, height = 3.5, dpi = 300
)

gene_order <- names(cluster_id)[order(cluster_id)]
mat_plot <- si_matrix[gene_order, , drop = FALSE]
row_anno <- data.frame(
  Gene = rownames(mat_plot),
  Cluster = cluster_id[rownames(mat_plot)]
)
plot_df_heat <- as.data.frame(mat_plot) %>%
  tibble::rownames_to_column("Gene") %>%
  pivot_longer(cols = -Gene, names_to = "condition", values_to = "SI") %>%
  left_join(row_anno, by = "Gene") %>%
  mutate(
    condition = factor(condition, levels = cond_order_spatial),
    Gene = factor(Gene, levels = rev(gene_order))
  )

p_main <- ggplot(plot_df_heat, aes(x = condition, y = Gene, fill = SI)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#5692cd", mid = "#F7F7F7", high = "#f06e6c",
    midpoint = 0, name = "SI",
    limit = c(-4, 2), oob = scales::squish
  ) +
  labs(x = NULL, y = NULL, title = paste0("Switching Index (K-means, k=", n_cluster, ")")) +
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right"
  )

if (requireNamespace("patchwork", quietly = TRUE)) {
  p_anno <- ggplot(row_anno, aes(x = 1, y = factor(Gene, levels = rev(gene_order)), fill = Cluster)) +
    geom_tile() +
    scale_fill_manual(values = cluster_pal, name = "Cluster") +
    theme_void() +
    theme(legend.position = "right")
  p_final <- p_anno + p_main + patchwork::plot_layout(widths = c(1, 20), guides = "collect") &
    theme(legend.position = "right")
  ggsave(
    file.path(output_dir, "figures", paste0(dataset, "_SI_heatmap.png")),
    p_final, width = 5, height = 6, dpi = 300
  )
} else {
  ggsave(
    file.path(output_dir, "figures", paste0(dataset, "_SI_heatmap.png")),
    p_main, width = 4.5, height = 6, dpi = 300
  )
}

# ----- GO / KEGG enrichment (optional packages) -----
if (!skip_enrich) {
  has_cp <- requireNamespace("clusterProfiler", quietly = TRUE)
  has_org <- requireNamespace("org.Hs.eg.db", quietly = TRUE)
  if (has_cp && has_org) {
    suppressPackageStartupMessages({
      library(clusterProfiler)
      library(org.Hs.eg.db)
    })

    enrich_go_list <- list()
    enrich_kegg_list <- list()
    for (cl in sort(unique(as.character(cluster_id)))) {
      genes_cl <- names(cluster_id)[as.character(cluster_id) == cl]
      if (length(genes_cl) < 2L) next

      enrich_go_list[[cl]] <- tryCatch(
        suppressMessages(
          enrichGO(
            gene = unique(genes_cl),
            OrgDb = org.Hs.eg.db,
            keyType = "SYMBOL",
            ont = "BP",
            pAdjustMethod = "BH",
            pvalueCutoff = 0.05,
            qvalueCutoff = 0.2,
            minGSSize = 5,
            maxGSSize = 500
          )
        ),
        error = function(e) {
          message("GO enrichment failed for ", cl, ": ", conditionMessage(e))
          NULL
        }
      )
      if (!is.null(enrich_go_list[[cl]]) && nrow(as.data.frame(enrich_go_list[[cl]])) > 0) {
        write.csv(
          as.data.frame(enrich_go_list[[cl]]),
          file.path(output_dir, "tables", paste0(dataset, "_", cl, "_GO_BP.csv")),
          row.names = FALSE
        )
      }

      gene_entrez <- tryCatch(
        bitr(unique(genes_cl), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
        error = function(e) NULL
      )
      if (!is.null(gene_entrez) && nrow(gene_entrez) > 0) {
        enrich_kegg_list[[cl]] <- tryCatch(
          suppressMessages(
            enrichKEGG(
              gene = gene_entrez$ENTREZID,
              organism = organism,
              pvalueCutoff = 0.05,
              pAdjustMethod = "BH"
            )
          ),
          error = function(e) {
            message("KEGG enrichment failed for ", cl, ": ", conditionMessage(e))
            NULL
          }
        )
        if (!is.null(enrich_kegg_list[[cl]]) && nrow(as.data.frame(enrich_kegg_list[[cl]])) > 0) {
          kegg_df <- as.data.frame(setReadable(enrich_kegg_list[[cl]], OrgDb = org.Hs.eg.db, keyType = "ENTREZID"))
          write.csv(
            kegg_df,
            file.path(output_dir, "tables", paste0(dataset, "_", cl, "_KEGG.csv")),
            row.names = FALSE
          )
        }
      }
    }

    # GO bubble plot across clusters
    go_list_plot <- list()
    for (cl in names(enrich_go_list)) {
      obj <- enrich_go_list[[cl]]
      if (is.null(obj) || nrow(as.data.frame(obj)) == 0) next
      go_list_plot[[cl]] <- as.data.frame(obj) %>%
        dplyr::slice_min(p.adjust, n = go_top_n, with_ties = FALSE) %>%
        mutate(cluster = cl)
    }
    go_ref <- bind_rows(go_list_plot)
    if (nrow(go_ref) > 0) {
      go_ref <- go_ref %>%
        mutate(
          cluster = factor(cluster, levels = sort(unique(as.character(cluster_id)))),
          neglog10p = -log10(p.adjust + 1e-10)
        )
      p_go <- ggplot(go_ref, aes(x = cluster, y = reorder(Description, -p.adjust))) +
        geom_point(aes(size = Count, color = neglog10p), alpha = 0.9) +
        scale_color_gradient(low = "#5692cd", high = "#f06e6c", name = "-Log10(P.adj)") +
        scale_size_continuous(name = "Gene Count", range = c(3, 10)) +
        labs(title = "GO BP enrichment by SI cluster", x = "Cluster", y = "GO term") +
        theme_classic(base_size = 10) +
        theme(
          axis.text.y = element_text(size = 7),
          axis.text.x = element_text(angle = 25, hjust = 1),
          plot.title = element_text(hjust = 0.5)
        )
      ggsave(
        file.path(output_dir, "figures", paste0(dataset, "_GO_bubble_by_cluster.png")),
        p_go, width = 8, height = 6, dpi = 300
      )
    }

    # Optional: pooled DEAPA genes GO+KEGG summary (Rmd 4.2 style, simplified)
    gene_all <- unique(DEAPA_genes_2)
    ego_all <- tryCatch(
      enrichGO(
        gene = gene_all, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "ALL",
        pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05
      ),
      error = function(e) NULL
    )
    gene_entrez_all <- tryCatch(
      bitr(gene_all, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
      error = function(e) NULL
    )
    ekegg_all <- NULL
    if (!is.null(gene_entrez_all) && nrow(gene_entrez_all) > 0) {
      ekegg_all <- tryCatch(
        enrichKEGG(
          gene = gene_entrez_all$ENTREZID, organism = organism,
          pvalueCutoff = 0.05, pAdjustMethod = "BH"
        ),
        error = function(e) NULL
      )
    }
    if (!is.null(ego_all) && nrow(as.data.frame(ego_all)) > 0) {
      write.csv(
        as.data.frame(ego_all),
        file.path(output_dir, "tables", paste0(dataset, "_DEAPA_genes_GO_ALL.csv")),
        row.names = FALSE
      )
    }
    if (!is.null(ekegg_all) && nrow(as.data.frame(ekegg_all)) > 0) {
      write.csv(
        as.data.frame(setReadable(ekegg_all, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")),
        file.path(output_dir, "tables", paste0(dataset, "_DEAPA_genes_KEGG.csv")),
        row.names = FALSE
      )
    }
  } else {
    message(
      "clusterProfiler / org.Hs.eg.db not installed; skipped GO/KEGG. ",
      "Install with BiocManager::install(c('clusterProfiler','org.Hs.eg.db'))."
    )
  }
} else {
  message("Enrichment skipped (--skip-enrich).")
}

cat("\nSaved SI matrix / clusters under:", file.path(output_dir, "tables"), "\n")
cat("Saved figures under:", file.path(output_dir, "figures"), "\n")
cat("Done.\n")
