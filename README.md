# HiGAT-APA

Graph attention–based high-confidence spot filtering for spatial alternative polyadenylation analysis

## About

Alternative polyadenylation (APA) is an important post-transcriptional regulatory mechanism, yet characterizing its spatial organization in spatial transcriptomics (ST) remains challenging because of sparse measurements, uncertain spot annotations, spatial dependencies, and the compositional nature of polyadenylation site (pA) usage.

**HiGAT-APA** is a computational framework that integrates multi-head graph attention networks (GATs) with Dirichlet–Multinomial residual modeling for reliable spatial APA analysis. The **HiGAT** module first constructs a K-nearest-neighbor spatial graph from spot coordinates to capture tissue topology, then trains a multi-head GAT for region prediction under annotation uncertainty, combining classification loss with a **spatial inconsistency loss** to down-weight unreliable spots. An adaptive knee-based confidence threshold selects high-confidence observations, exported as `{dataset}_HiGAT.h5ad` (`obs['high_confidence']`) to subset the PA count matrix. Downstream analysis then computes residuals on the filtered PA matrix to identify dsAPA, performs enrichment analysis, and calculates Switching Index (SI) profiles to quantify APA dynamics across spatial domains.

**Step-by-step tutorial:** see `[TUTORIAL.md](Tutorial.md)`.

## Repository structure

```text
HiGAT-APA/
├── run_higat_apa.py          # Step 1 — CLI entry for HiGAT filtering
├── requirements.txt
├── TUTORIAL.md               # End-to-end tutorial (DLPFC_151673)
├── examples/
│   └── DLPFC_151673/         # Demo inputs (download large files from Zenodo)
├── higat_apa/                # Python modules
├── output/                   # HiGAT results (created on run)
└── downstream_pasta/         # Steps 2–4 (R): PASTA → DEAPA → SI
    ├── prepare_seurat_pasta.R
    ├── run_deapa_after_filter.R
    ├── run_si_clustering.R
    ├── pasta_utils.R
    ├── install.R
    └── data/                 # Intermediate Seurat RDS (created by Step 2)
```



## Requirements (Python)

- Python >= 3.8
- PyTorch, [PyTorch Geometric](https://pytorch-geometric.readthedocs.io/en/latest/install/installation.html)
- See `requirements.txt` (scanpy, anndata, scikit-learn, SpaGCN, …)

```bash
pip install torch
pip install torch-geometric
pip install -r requirements.txt
```



## Quick start (Step 1)

**Example data:** download the DLPFC_151673 files from Zenodo  
[https://doi.org/10.5281/zenodo.22734434](https://doi.org/10.5281/zenodo.22734434)  
into `examples/DLPFC_151673/` (see [`examples/DLPFC_151673/README.md`](examples/DLPFC_151673/README.md)).

From the **repository root** (preferred: pass h5ad via CLI, no source edits):

```bash
python run_higat_apa.py \
  --input-h5ad examples/DLPFC_151673/DLPFC_151673.h5ad \
  --dataset DLPFC_151673
```

If `examples/DLPFC_151673/DLPFC_151673.h5ad` exists, `python run_higat_apa.py` alone also uses that demo path.

### CLI options (`run_higat_apa.py`)


| Argument                    | Default                                    | Description                                  |
| --------------------------- | ------------------------------------------ | -------------------------------------------- |
| `--input-h5ad`              | demo path if present                       | **Primary** APA h5ad path                    |
| `--data-dir`                | —                                          | Alternative: directory with `{dataset}.h5ad` |
| `--dataset`                 | `DLPFC_151673`                             | Name used in outputs                         |
| `--output-dir`              | `./output/random_noise_{noise}/{dataset}/` | Output directory                             |
| `--epochs`                  | `200`                                      | Training epochs                              |
| `--random-noise`            | `0`                                        | Boundary-noise ratio(s)                      |
| `--seed`                    | `25`                                       | Random seed                                  |
| `--heads` / `--hidden`      | `2` / `32`                                 | GAT heads / hidden size                      |
| `--refinement`              | off                                        | SpaGCN-style label refinement                |
| `--min-keep` / `--max-keep` | auto / `0.9`                               | Knee keep-ratio bounds                       |
| `--no-save-h5ad`            | off                                        | Skip exporting HiGAT h5ad                    |


```bash
python run_higat_apa.py --help
```



### Input h5ad requirements

- `obs['ground_truth']` — region / layer labels
- `obsm['spatial']` — spot coordinates (or `array_row`/`array_col` / `x_array`/`y_array`)



## Key modules


| Module          | Function                                      | Description                      |
| --------------- | --------------------------------------------- | -------------------------------- |
| `data.py`       | `add_boundary_noise_by_neighbor_disagreement` | Boundary-prioritized label noise |
| `data.py`       | `build_spatial_graph`                         | 6-NN graph + 60/20/20 split      |
| `model.py`      | `RobustSpatialGNN`                            | Two-layer GAT                    |
| `loss.py`       | `UncertaintyAwareLoss`                        | CE + spatial inconsistency loss  |
| `confidence.py` | `auto_confidence_threshold_by_knee`           | Adaptive keep ratio              |
| `visualize.py`  | spatial / UMAP panels                         | QC figures                       |




## Outputs (Step 1)

```text
output/random_noise_{noise}/{dataset}/
```


| File                                        | Description                                                    |
| ------------------------------------------- | -------------------------------------------------------------- |
| `{dataset}_HiGAT.h5ad`                      | All spots + `high_confidence`, `model_confidence`, predictions |
| `all_result_combined.csv`                   | ARI/NMI/… and keep-ratio metrics                               |
| `*_confidence_sorted_knee_*.png`            | Confidence curve + knee                                        |
| `spatial_plot_contrast_during_training.png` | Spatial panel                                                  |
| `pred_label_filter_comparison_umap.png`     | UMAP before/after                                              |




### h5ad columns used downstream


| Column             | Description                                         |
| ------------------ | --------------------------------------------------- |
| `high_confidence`  | `TRUE` = spot retained by HiGAT                     |
| `spot_status`      | `"High Confidence"` / `"Normal"` (alternative flag) |
| `model_confidence` | Max softmax probability                             |




## Downstream analysis (R, Steps 2–4)


| Step | Script                     | Role                          |
| ---- | -------------------------- | ----------------------------- |
| 2    | `prepare_seurat_pasta.R`   | Seurat + `CalcPolyAResiduals` |
| 3    | `run_deapa_after_filter.R` | dsAPA / DEAPA on HiGAT spots  |
| 4    | `run_si_clustering.R`      | SI matrix, k-means, GO/KEGG   |


All three accept command-line arguments (see `[TUTORIAL.md](Tutorial.md)` and `[downstream_pasta/data/README.md](downstream_pasta/data/README.md)`).