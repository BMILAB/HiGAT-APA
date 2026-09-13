# Downstream DEAPA + SI Analysis (PASTA)

R workflow for **DEAPA / dsAPA** and **Switching Index (SI) clustering** on HiGAT-filtered spots.

> **Prerequisite:** Run HiGAT spot filtering first — see the main [`README.md`](../../README.md) and [`TUTORIAL.md`](../../Tutorial.md).

## Pipeline overview

| Step | Script | Language | Description |
|------|--------|----------|-------------|
| 1 | `../run_higat_apa.py` | Python | HiGAT spot filtering → `{dataset}_HiGAT.h5ad` |
| 2 | `../prepare_seurat_pasta.R` | R | Seurat + `CalcPolyAResiduals` on **all spots** |
| 3 | `../run_deapa_after_filter.R` | R | DEAPA on HiGAT-retained spots → dsAPA tables |
| 4 | `../run_si_clustering.R` | R | SI matrix → k-means → GO/KEGG |

Steps 2 and 3–4 run from the `downstream_pasta/` directory. Step 2 can run in parallel with Step 1; Step 3 needs both Step 1 h5ad and Step 2 RDS; Step 4 needs Step 3 DEAPA CSV (+ Seurat RDS, optionally HiGAT h5ad).

```text
Step 1 (Python)  ──►  {dataset}_HiGAT.h5ad  ──┐
                                               ├──► Step 3: DEAPA CSV ──► Step 4: SI / GO / KEGG
Step 2 (R)       ──►  {dataset}_seu_pasta_residuals.rds ──┘
         ▲
    examples/{dataset}/  (metadata + anno_3utr.rds)
```

---

## Input files (demo under `examples/DLPFC_151673/`)

Place example inputs next to `downstream_pasta/`:

| File | Demo path | Description |
|------|-----------|-------------|
| `{dataset}.h5ad` | `../examples/DLPFC_151673/DLPFC_151673.h5ad` | Step 1 Python input |
| `{dataset}_metadata.tsv` | `../examples/DLPFC_151673/DLPFC_151673_metadata.tsv` | Spot coordinates + region labels |
| `{dataset}_anno_3utr.rds` | `../examples/DLPFC_151673/DLPFC_151673_anno_3utr.rds` | 3′UTR PA count matrix + movAPA annotation |

`prepare_seurat_pasta.R` defaults to `../examples/{dataset}/{dataset}_metadata.tsv` and `{dataset}_anno_3utr.rds`.
Download large demo files from Zenodo first: https://doi.org/10.5281/zenodo.22734434  
(see [`../../examples/DLPFC_151673/README.md`](../../examples/DLPFC_151673/README.md)).
Intermediate Seurat RDS is still written under `downstream_pasta/data/`.

**Metadata** must contain either:

- `row`, `col`, `barcode`, `layer_guess` (DLPFC style), or
- `row`, `col`, `sample_id`, `condition`

### How `{short}_anno_3utr.rds` is produced

This file is **not generated** by `prepare_seurat_pasta.R`. It must be prepared upstream from your spatial RNA / PA data:

```text
Spatial RNA-seq (or ST) data
        │
        ▼
  scAPAtrap — extract poly(A) sites in 3′UTR regions
        │
        ▼
  movAPA  — annotate PA sites
        │
        ▼
  Save as movAPA PACdataset object  →  {short}_anno_3utr.rds
```

Expected object structure:

| Slot / field | Content |
|--------------|---------|
| `@counts` | PA site count matrix (PA sites × spots) |
| `@anno` | Per-site metadata: `gene`, `gene_to_symbol`, `gene_symbol_only`, `chr`, `coord`, `strand`, … |

**Alternative to RDS** — if you export PA matrix + metadata as CSV instead, set `--pa-rds NA` and provide `--pa-count-csv` / `--pa-metadata-csv`.

---

## Requirements (R)

```bash
Rscript --vanilla install.R
```

- R >= 4.1
- Seurat, PASTA, dplyr, tidyr, tibble, ggplot2, hdf5r
- Step 4 enrichment: `clusterProfiler`, `org.Hs.eg.db` (optional; use `--skip-enrich` to skip)
- Optional: `patchwork`, `scales`

Run with `--vanilla` if your `.Rprofile` causes issues.

---

## Step 2 — Prepare Seurat + PASTA residuals

```bash
cd downstream_pasta
Rscript --vanilla prepare_seurat_pasta.R \
  --dataset DLPFC_151673 \
  --metadata ../examples/DLPFC_151673/DLPFC_151673_metadata.tsv \
  --pa-rds ../examples/DLPFC_151673/DLPFC_151673_anno_3utr.rds \
  --output-rds data/DLPFC_151673_seu_pasta_residuals.rds
```

(Or simply `Rscript --vanilla prepare_seurat_pasta.R --dataset DLPFC_151673`.)

### CLI options (Step 2)

| Argument | Default | Description |
|----------|---------|-------------|
| `--dataset` | `DLPFC_151673` | Dataset name (also used as file-name prefix) |
| `--metadata` | `../examples/{dataset}/{dataset}_metadata.tsv` | Spot metadata |
| `--pa-rds` | `../examples/{dataset}/{dataset}_anno_3utr.rds` | movAPA PA RDS (`NA` to use CSV) |
| `--pa-count-csv` / `--pa-metadata-csv` | — | CSV alternative |
| `--output-rds` | `data/{dataset}_seu_pasta_residuals.rds` | Output Seurat RDS |
| `--gene-h5` | `NA` | Optional 10X RNA h5 |
| `--min-pa-sites` | `2` | Min PA sites per gene |
| `--gene-names` | `gene_id` | Gene column in meta.features |

### What Step 2 does

1. Load PA count matrix + annotation from RDS (or CSV pair).
2. Group by gene; keep genes with **≥ 2 PA sites**.
3. Set PA site row names to `gene_symbol_only` (e.g. `FTH1.1`) → `polyA_ID` in DEAPA.
4. Run `CalcPolyAResiduals()`; residuals in `polyA` assay `scale.data`.

### Step 2 output

```text
data/{dataset}_seu_pasta_residuals.rds
```

---

## Step 3 — DEAPA on HiGAT-filtered spots

```bash
cd downstream_pasta
Rscript --vanilla run_deapa_after_filter.R \
  --dataset DLPFC_151673 \
  --higat-h5ad ../output/random_noise_0/DLPFC_151673/DLPFC_151673_HiGAT.h5ad \
  --seurat-rds data/DLPFC_151673_seu_pasta_residuals.rds \
  --output-dir output/DLPFC_151673 \
  --padj 0.05 \
  --group-col condition
```

### CLI options (Step 3)

| Argument | Default | Description |
|----------|---------|-------------|
| `--dataset` | `DLPFC_151673` | Dataset name |
| `--higat-h5ad` | `../output/random_noise_0/{dataset}/{dataset}_HiGAT.h5ad` | HiGAT export |
| `--seurat-rds` | `data/{dataset}_seu_pasta_residuals.rds` | Step 2 RDS |
| `--output-dir` | `output/{dataset}` | Output directory |
| `--padj` | `0.05` | Significance cutoff |
| `--group-col` | `condition` | Spatial domain column |
| `--gene-names` | `gene_id` | Gene column |
| `--compute-residuals-if-missing` | off | Recompute residuals if needed |

### What Step 3 does

1. Read `{dataset}_HiGAT.h5ad` → extract `high_confidence` barcodes.
2. Subset Seurat to retained spots.
3. For each layer in `condition`, run one-vs-other DEAPA on PASTA `scale.data`.
4. Save significant and full DEAPA tables; print **dsAPA** summary.

### Step 3 outputs

```text
output/{dataset}/
├── {dataset}_DEAPA_filter.csv   # padj < cutoff
└── {dataset}_DEAPA_all.csv      # all tested PA sites
```

### Console summary (paper terminology)

| Term | Meaning |
|------|---------|
| **DEAPA rows** | Significant test records (may repeat across layers) |
| **dsAPA** | Deduplicated significant PA sites (`unique(polyA_ID)`) |
| **dsAPA gene** | Deduplicated significant genes (`unique(gene_id)`) |

### DEAPA CSV columns

| Column | Description |
|--------|-------------|
| `polyA_ID` | PA site ID (e.g. `FTH1.1`) |
| `gene_id` | Parent gene symbol |
| `target` | Layer tested (one-vs-other) |
| `Estimate` | Effect size on PASTA residual |
| `padj` | Adjusted p-value |
| `Regulation` | `Up` / `Down` |

---

## Step 4 — SI clustering + GO/KEGG

Builds a gene × domain **Switching Index** matrix from PASTA residuals for DEAPA genes, clusters with **k-means (default k=3)**, and runs per-cluster **GO BP** / **KEGG** enrichment.

Logic matches `GAT_PASTA_DLPFC73.Rmd` sections **4.2.2** and **4.2.3**.

```bash
cd downstream_pasta
Rscript --vanilla run_si_clustering.R \
  --dataset DLPFC_151673 \
  --deapa-csv output/DLPFC_151673/DLPFC_151673_DEAPA_filter.csv \
  --seurat-rds data/DLPFC_151673_seu_pasta_residuals.rds \
  --higat-h5ad ../output/random_noise_0/DLPFC_151673/DLPFC_151673_HiGAT.h5ad \
  --k 3 \
  --output-dir output/DLPFC_151673/si_clustering
```

### CLI options (Step 4)

| Argument | Default | Description |
|----------|---------|-------------|
| `--dataset` | `DLPFC_151673` | Dataset name |
| `--deapa-csv` | `output/{dataset}/{dataset}_DEAPA_filter.csv` | Significant DEAPA table |
| `--seurat-rds` | Step 2 RDS | Residuals + `condition` |
| `--higat-h5ad` | Step 1 h5ad | Subset high-confidence spots (optional) |
| `--no-higat-subset` | off | Use all Seurat spots |
| `--k` | `3` | k-means clusters |
| `--seed` | `123` | k-means seed |
| `--group-col` | `condition` | Domain column |
| `--skip-enrich` | off | Skip GO/KEGG |
| `--go-top-n` | `10` | Top GO terms per cluster in bubble plot |
| `--organism` | `hsa` | KEGG organism code |

### Step 4 outputs

```text
output/{dataset}/si_clustering/
├── tables/
│   ├── {dataset}_si_matrix.csv
│   ├── {dataset}_si_cluster_k3.csv
│   ├── {dataset}_Cluster_*_GO_BP.csv
│   ├── {dataset}_Cluster_*_KEGG.csv
│   ├── {dataset}_DEAPA_genes_GO_ALL.csv
│   └── {dataset}_DEAPA_genes_KEGG.csv
└── figures/
    ├── {dataset}_SI_cluster_profiles.png
    ├── {dataset}_SI_heatmap.png
    └── {dataset}_GO_bubble_by_cluster.png
```

---

## Full reproduction example

```bash
# Step 1 — HiGAT (repository root)
python run_higat_apa.py \
  --input-h5ad examples/DLPFC_151673/DLPFC_151673.h5ad \
  --dataset DLPFC_151673

# Steps 2–4 — DEAPA + SI
cd downstream_pasta
Rscript --vanilla prepare_seurat_pasta.R
Rscript --vanilla run_deapa_after_filter.R
Rscript --vanilla run_si_clustering.R
```

Windows PowerShell example:

```powershell
cd E:\path\to\HiGAT-APA
python run_higat_apa.py --input-h5ad examples/DLPFC_151673/DLPFC_151673.h5ad --dataset DLPFC_151673

cd downstream_pasta
& "D:\R.4.4\R-4.4.1\bin\Rscript.exe" --vanilla .\prepare_seurat_pasta.R
& "D:\R.4.4\R-4.4.1\bin\Rscript.exe" --vanilla .\run_deapa_after_filter.R
& "D:\R.4.4\R-4.4.1\bin\Rscript.exe" --vanilla .\run_si_clustering.R
```

---

## Related files

| File | Role |
|------|------|
| `../prepare_seurat_pasta.R` | Step 2 entry (CLI) |
| `../run_deapa_after_filter.R` | Step 3 entry (CLI) |
| `../run_si_clustering.R` | Step 4 entry (CLI) |
| `../pasta_utils.R` | DEAPA helpers, h5ad reader, CLI parser |
| `../install.R` | Optional R dependency installer |
| `../../TUTORIAL.md` | End-to-end tutorial |

## PASTA reference

https://satijalab.org/seurat/articles/pasta_vignette.html

## Third-party software

DEAPA analysis uses **PASTA**. Please cite PASTA when using this component. Enrichment uses **clusterProfiler** / **org.Hs.eg.db**.
