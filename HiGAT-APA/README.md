# HiGAT-APA

Graph-attention based high-confidence spot filtering for spatial alternative polyadenylation analysis

## About

**HiGAT-APA** filters barcoded spatial transcriptomics spots before spatial alternative polyadenylation (APA) analysis. It builds a K-nearest-neighbor graph on APA profiles, trains a two-layer graph attention network to predict tissue regions, and keeps high-confidence spots with an adaptive knee threshold on softmax probabilities. Retained spots are written to `{dataset}_HiGAT.h5ad` (`obs['high_confidence']`) for PASTA residual normalization, domain-specific APA (dsAPA) testing, and Switching Index (SI) clustering in R.

**Step-by-step tutorial:** see [`Tutorial.md`](Tutorial.md).

## Repository structure

```text
./
├── run_higat_apa.py          # Step 1 — CLI entry for HiGAT filtering
├── requirements.txt
├── Tutorial.md               # End-to-end tutorial (DLPFC_151673)
├── examples/
│   └── DLPFC_151673/         # Demo inputs; download from Zenodo (not stored in Git)
├── higat_apa/                # Python modules
├── output/                   # HiGAT results (created on run)
└── downstream_pasta/         # Steps 2–4 (R): PASTA → dsAPA → SI
    ├── prepare_seurat_pasta.R
    ├── run_deapa_after_filter.R
    ├── run_si_clustering.R
    ├── pasta_utils.R
    ├── install.R
    └── data/                 # Intermediate Seurat RDS (created by Step 2)
```

## Requirements 

- Python >= 3.8
- PyTorch, [PyTorch Geometric](https://pytorch-geometric.readthedocs.io/en/latest/install/installation.html)
- See `requirements.txt` (scanpy, anndata, scikit-learn, SpaGCN, …)

Analyses in this study were run on a server with an Intel Xeon Gold 6248R CPU (3.00 GHz, 24 cores), 512 GB of RAM and an NVIDIA GeForce RTX 4090 GPU. The same pipeline was verified on a local Windows workstation (Intel Core i5-13400F, 10 cores / 16 threads, 32 GB RAM; GPU not enabled). On three datasets with thousands of spots (DLPFC, Colorectal Cancer and DMG), end-to-end runtime was about 5–6 min, with peak memory about 6–12 GB. A practical minimum is a standard desktop with at least 16 GB of RAM; a GPU is not required.

```bash
pip install torch
pip install torch-geometric
pip install -r requirements.txt
```

## Example data

The DLPFC example files are too large for GitHub (folder name `DLPFC_151673` only). Download them from Zenodo and place the files in `examples/DLPFC_151673/` before Quick start:

https://doi.org/10.5281/zenodo.22734434

```text
examples/DLPFC_151673/
├── DLPFC_151673.h5ad
├── DLPFC_151673_metadata.tsv
└── DLPFC_151673_anno_3utr.rds
```

## Quick start (Step 1)

From the **repository root** (preferred: pass h5ad via CLI, no source edits):

```bash
python run_higat_apa.py \
  --input-h5ad examples/DLPFC_151673/DLPFC_151673.h5ad \
  --dataset DLPFC_151673
```

If `examples/DLPFC_151673/DLPFC_151673.h5ad` exists, `python run_higat_apa.py` alone also uses that demo path.

### CLI options (`run_higat_apa.py`)

| Argument | Default | Description |
|----------|---------|-------------|
| `--input-h5ad` | demo path if present | **Primary** APA h5ad path |
| `--data-dir` | — | Alternative: directory with `{dataset}.h5ad` |
| `--dataset` | `DLPFC_151673` | Name used in outputs |
| `--output-dir` | `./output/random_noise_{noise}/{dataset}/` | Output directory |
| `--epochs` | `200` | Training epochs |
| `--random-noise` | `0` | Boundary-noise ratio(s) |
| `--seed` | `25` | Random seed |
| `--heads` / `--hidden` | `2` / `32` | GAT heads / hidden size |
| `--refinement` | off | SpaGCN-style label refinement |
| `--min-keep` / `--max-keep` | auto / `0.9` | Knee keep-ratio bounds |
| `--no-save-h5ad` | off | Skip exporting HiGAT h5ad |

```bash
python run_higat_apa.py --help
```

### Input h5ad requirements

- `obs['ground_truth']` — region / layer labels
- `obsm['spatial']` — spot coordinates (or `array_row`/`array_col` / `x_array`/`y_array`)

## Key modules

| Module | Function | Description |
|--------|----------|-------------|
| `data.py` | `add_boundary_noise_by_neighbor_disagreement` | Boundary-prioritized label noise |
| `data.py` | `build_spatial_graph` | 6-NN graph + 60/20/20 split |
| `model.py` | `RobustSpatialGNN` | Two-layer GAT |
| `loss.py` | `UncertaintyAwareLoss` | CE + spatial consistency |
| `confidence.py` | `auto_confidence_threshold_by_knee` | Adaptive keep ratio |
| `visualize.py` | spatial / UMAP panels | QC figures |

## Outputs (Step 1)

```text
output/random_noise_{noise}/{dataset}/
```

| File | Description |
|------|-------------|
| `{dataset}_HiGAT.h5ad` | All spots + `high_confidence`, `model_confidence`, predictions |
| `all_result_combined.csv` | ARI/NMI/… and keep-ratio metrics |
| `*_confidence_sorted_knee_*.png` | Confidence curve + knee |
| `spatial_plot_contrast_during_training.png` | Spatial panel |
| `pred_label_filter_comparison_umap.png` | UMAP before/after |

### h5ad columns used downstream

| Column | Description |
|--------|-------------|
| `high_confidence` | `TRUE` = spot retained by HiGAT |
| `spot_status` | `"High Confidence"` / `"Normal"` (alternative flag) |
| `model_confidence` | Max softmax probability |

## Downstream analysis (R, Steps 2–4)

| Step | Script | Role |
|------|--------|------|
| 2 | `prepare_seurat_pasta.R` | Seurat + `CalcPolyAResiduals` |
| 3 | `run_deapa_after_filter.R` | dsAPA on HiGAT spots |
| 4 | `run_si_clustering.R` | SI matrix, k-means, GO/KEGG |

Commands, inputs, and output columns are in [`Tutorial.md`](Tutorial.md). Script names, the `--deapa-csv` flag, and CSV names such as `{dataset}_DEAPA_filter.csv` keep `DEAPA` (filename only); the analysis is dsAPA.

## Note: analytical scope

The following two points explain which APA events the method analyses, and how pA sites were identified upstream in this study.

### Supported APA event types

HiGAT-APA tests spatial usage of pre-annotated **3′UTR tandem APA (UTR-APA)** site counts (for example scAPAtrap → movAPA `*_anno_3utr.rds`), then filters high-confidence spots and runs PASTA dsAPA testing. It does not detect alternative last exons (ALE) resulting from the coupling of APA and splicing; the latter requires separate quantification using splice-aware tools.

### Upstream pA site definition

Sites are defined before HiGAT-APA. This study used [scAPAtrap](https://github.com/BMILAB/scAPAtrap) peak calling (`tails.search = "no"`), [movAPA](https://github.com/BMILAB/movAPA) internal-priming control (`removePACdsIP`, with PolyA_DB rescue at *d* = 50), and `mergePACds` (*d* = 24 nt). Only 3′UTR sites (`ftr == "3UTR"`) were kept. Within each gene and strand, sites are labelled `.p0` / `.m`* / `.d*` from proximal to distal; tandem sites that remain separable after the 24-nt window stay distinct and are tested separately. HiGAT-APA does not rediscover or re-cluster cleavage sites.
