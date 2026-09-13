# downstream_pasta

R scripts for PASTA-based DEAPA / dsAPA analysis and Switching Index (SI) clustering on HiGAT-filtered spots.

**Full documentation:** see [`data/README.md`](data/README.md) for inputs, Steps 2–4 CLI, outputs, and terminology.

**End-to-end tutorial:** see [`../TUTORIAL.md`](../Tutorial.md).

**HiGAT filtering (Step 1):** see the main [`README.md`](../README.md).

| Script | Step |
|--------|------|
| `prepare_seurat_pasta.R` | 2 — Seurat + PASTA residuals |
| `run_deapa_after_filter.R` | 3 — DEAPA / dsAPA |
| `run_si_clustering.R` | 4 — SI clustering + GO/KEGG |
| `install.R` | Optional dependency installer |
