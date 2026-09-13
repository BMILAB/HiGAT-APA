# Optional R package installer for HiGAT-APA downstream (Steps 2–4)

pkgs_cran <- c("dplyr", "tidyr", "tibble", "ggplot2", "hdf5r", "patchwork", "scales")
pkgs_bioc <- c("Seurat", "clusterProfiler", "org.Hs.eg.db")

install_if_missing <- function(pkgs, bioc = FALSE) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      message("Installing: ", p)
      if (bioc) {
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
          install.packages("BiocManager")
        }
        BiocManager::install(p, ask = FALSE, update = FALSE)
      } else {
        install.packages(p)
      }
    }
  }
}

install_if_missing(pkgs_cran, bioc = FALSE)
install_if_missing(pkgs_bioc, bioc = TRUE)

# PASTA: follow https://satijalab.org/seurat/articles/pasta_vignette.html
if (!requireNamespace("PASTA", quietly = TRUE)) {
  message("Please install PASTA separately (see PASTA vignette / Seurat docs).")
}

message("Done. Remotes / PASTA may still need manual install.")
