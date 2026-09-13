# HiGAT-APA Tutorial (DLPFC_151673)

End-to-end walkthrough from APA h5ad to dsAPA and SI clustering.

## 0. Environment

**Python (Step 1)**

```bash
cd HiGAT-APA   # repository root of this package
pip install torch           # match your CUDA/CPU
pip install torch-geometric
pip install -r requirements.txt
```

**R (Steps 2–4)**

```bash
cd downstream_pasta
Rscript install.R
# Install PASTA following:
# https://satijalab.org/seurat/articles/pasta_vignette.html
```
## 1. Example data

Large demo files are hosted on **Zenodo** (not in this Git repository):

**DOI:** https://doi.org/10.5281/zenodo.22734434

Download the three files below into `examples/DLPFC_151673/` (see also [`examples/DLPFC_151673/README.md`](examples/DLPFC_151673/README.md)):

| File | Location (after download) |
|------|----------|
| APA AnnData (full) | `examples/DLPFC_151673/DLPFC_151673.h5ad` |
| Spot metadata | `examples/DLPFC_151673/DLPFC_151673_metadata.tsv` |
| PA annotation RDS | `examples/DLPFC_151673/DLPFC_151673_anno_3utr.rds` |

h5ad requirements: `obs['ground_truth']`, `obsm['spatial']`.

File naming uses `{dataset}_*` so one `--dataset` value matches all demo inputs.

## 2. Step 1 — HiGAT filtering (Python)

```bash
python run_higat_apa.py \
  --input-h5ad examples/DLPFC_151673/DLPFC_151673.h5ad \
  --dataset DLPFC_151673
```
### Parameters used above

| Argument | Meaning |
|----------|---------|
| `--input-h5ad` | Path to the APA AnnData (`.h5ad`) |
| `--dataset` | Dataset name used in output folders and file names |

For other options (`--epochs`, `--output-dir`, …), run `python run_higat_apa.py --help`.

Expected output:

```text
output/random_noise_0/DLPFC_151673/
├── DLPFC_151673_HiGAT.h5ad
├── all_result_combined.csv
└── *.png
```

`obs['high_confidence']` in the h5ad is the bridge to R DEAPA.

## 3. Step 2 — Seurat + PASTA residuals (R)

```bash
cd downstream_pasta
Rscript prepare_seurat_pasta.R \
  --dataset DLPFC_151673 \
  --metadata ../examples/DLPFC_151673/DLPFC_151673_metadata.tsv \
  --pa-rds ../examples/DLPFC_151673/DLPFC_151673_anno_3utr.rds \
  --output-rds data/DLPFC_151673_seu_pasta_residuals.rds
```
On Windows, if `Rscript` is not on PATH, use the full path, e.g. `"D:\R.4.4\R-4.4.1\bin\Rscript.exe"`.


### Parameters used above

| Argument | Meaning |
|----------|---------|
| `--dataset` | Dataset name; also used as the file-name prefix |
| `--metadata` | Spot coordinates and domain labels |
| `--pa-rds` | PA count matrix + annotation (movAPA-style RDS) |
| `--output-rds` | Output Seurat object with PASTA residuals |

Step 2 can run in parallel with Step 1.

## 4. Step 3 — dsAPA / DEAPA (R)

```bash
Rscript run_deapa_after_filter.R \
  --dataset DLPFC_151673 \
  --higat-h5ad ../output/random_noise_0/DLPFC_151673/DLPFC_151673_HiGAT.h5ad \
  --seurat-rds data/DLPFC_151673_seu_pasta_residuals.rds \
  --output-dir output/DLPFC_151673 \
  --padj 0.05 \
  --group-col condition
```

### Parameters used above

| Argument | Meaning |
|----------|---------|
| `--dataset` | Dataset name used in paths and output file names |
| `--higat-h5ad` | HiGAT export; keeps high-confidence spots |
| `--seurat-rds` | Step 2 Seurat object with PASTA residuals |
| `--output-dir` | Directory for DEAPA CSV tables |
| `--padj` | Adjusted p-value cutoff for `*_DEAPA_filter.csv` |
| `--group-col` | Metadata column for spatial domains / layers |

Expected:

```text
output/DLPFC_151673/
├── DLPFC_151673_DEAPA_filter.csv   # padj < 0.05
└── DLPFC_151673_DEAPA_all.csv      # all tested PA sites
```

Console summary uses paper terms: **DEAPA rows**, **dsAPA** (unique `polyA_ID`), **dsAPA gene** (unique `gene_id`).

## 5. Step 4 — SI clustering + GO/KEGG (R)

Logic follows `GAT_PASTA_DLPFC73.Rmd` sections 4.2.2 / 4.2.3:

```bash
Rscript run_si_clustering.R \
  --dataset DLPFC_151673 \
  --deapa-csv output/DLPFC_151673/DLPFC_151673_DEAPA_filter.csv \
  --seurat-rds data/DLPFC_151673_seu_pasta_residuals.rds \
  --higat-h5ad ../output/random_noise_0/DLPFC_151673/DLPFC_151673_HiGAT.h5ad \
  --k 3 \
  --output-dir output/DLPFC_151673/si_clustering
```


### Parameters used above

| Argument | Meaning |
|----------|---------|
| `--dataset` | Dataset name used in paths and output prefixes |
| `--deapa-csv` | Significant DEAPA genes used for SI clustering |
| `--seurat-rds` | Seurat object providing PASTA residuals |
| `--higat-h5ad` | HiGAT file to subset high-confidence spots |
| `--k` | Number of k-means clusters on the SI matrix (paper default: 3) |
| `--output-dir` | Directory for SI tables and figures |

Expected:

```text
output/DLPFC_151673/si_clustering/
├── tables/
│   ├── DLPFC_151673_si_matrix.csv
│   ├── DLPFC_151673_si_cluster_k3.csv
│   ├── DLPFC_151673_Cluster_*_GO_BP.csv
│   └── DLPFC_151673_Cluster_*_KEGG.csv
└── figures/
    ├── DLPFC_151673_SI_cluster_profiles.png
    ├── DLPFC_151673_SI_heatmap.png
    └── DLPFC_151673_GO_bubble_by_cluster.png
```

GO/KEGG requires `clusterProfiler` and `org.Hs.eg.db`. Use `--skip-enrich` to only run SI + k-means.
