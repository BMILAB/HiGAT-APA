"""
HiGAT-APA main pipeline (Step 1 — Python).

Workflow position
-----------------
Step 1 (this script)  ->  Step 2 R (prepare_seurat_pasta.R)
                      ->  Step 3 R (run_deapa_after_filter.R)
                      ->  Step 4 R (run_si_clustering.R)

Steps 1 and 2 are independent. Step 3 requires both the HiGAT h5ad (Step 1)
and Seurat RDS (Step 2). Step 4 uses DEAPA tables + Seurat residuals.

This script:
  1. Loads APA spatial transcriptomics data
  2. Injects boundary-aware label noise (simulation / robustness)
  3. Trains a 2-layer GAT for spatial region prediction
  4. Filters spots by adaptive confidence threshold (knee/elbow)
  5. Exports metrics, figures, and {dataset}_HiGAT.h5ad for Step 3 DEAPA in R

The h5ad file bridges Python -> R: obs['high_confidence'] marks retained spots.

Examples (from repository root):
    python run_higat_apa.py \\
      --input-h5ad examples/DLPFC_151673/DLPFC_151673.h5ad \\
      --dataset DLPFC_151673

    python run_higat_apa.py --data-dir examples/DLPFC_151673 --dataset DLPFC_151673
"""

from __future__ import annotations

import argparse
import os
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import torch

from higat_apa.data import build_spatial_graph, add_boundary_noise_by_neighbor_disagreement
from higat_apa.model import RobustSpatialGNN
from higat_apa.train import train_model
from higat_apa.confidence import (
    extract_reliable_spots,
    auto_confidence_threshold_by_knee,
    detect_label_errors,
)
from higat_apa.visualize import plot_confidence_sorted_knee_figure, plot_spatial_panel_and_umap_comparison
from higat_apa import data_loader as usa

warnings.filterwarnings("ignore")


def mk_dir(path):
    """Create directory if it does not exist."""
    os.makedirs(path, exist_ok=True)


def parse_args():
    ap = argparse.ArgumentParser(
        description="HiGAT-APA Step 1: GAT training and high-confidence spot filtering."
    )
    ap.add_argument(
        "--input-h5ad",
        type=str,
        default=None,
        help="Primary input: path to APA h5ad (obs['ground_truth'], obsm['spatial']).",
    )
    ap.add_argument(
        "--data-dir",
        type=str,
        default=None,
        help="Alternative: directory containing {dataset}.h5ad (used if --input-h5ad is omitted).",
    )
    ap.add_argument(
        "--dataset",
        type=str,
        default="DLPFC_151673",
        help="Dataset name used in output paths and metrics (default: DLPFC_151673).",
    )
    ap.add_argument(
        "--output-dir",
        type=str,
        default=None,
        help="Output directory. Default: ./output/random_noise_{noise}/{dataset}/",
    )
    ap.add_argument("--epochs", type=int, default=200, help="Training epochs (default: 200).")
    ap.add_argument(
        "--random-noise",
        type=float,
        nargs="+",
        default=[0.0],
        help="Boundary-noise ratio(s) to sweep (default: 0).",
    )
    ap.add_argument("--seed", type=int, default=25, help="Random seed (default: 25).")
    ap.add_argument("--heads", type=int, default=2, help="GAT attention heads (default: 2).")
    ap.add_argument("--hidden", type=int, default=32, help="Hidden channels (default: 32).")
    ap.add_argument(
        "--refinement",
        action="store_true",
        help="Apply SpaGCN-style spatial label refinement.",
    )
    ap.add_argument(
        "--no-save-h5ad",
        action="store_true",
        help="Do not export {dataset}_HiGAT.h5ad (needed for R DEAPA by default).",
    )
    ap.add_argument(
        "--min-keep",
        type=float,
        default=None,
        help="Knee threshold min keep ratio (default: 0.6 for Sample_S2_rep1_PA else 0.4).",
    )
    ap.add_argument(
        "--max-keep",
        type=float,
        default=0.9,
        help="Knee threshold max keep ratio (default: 0.9).",
    )
    return ap.parse_args()


def run_one_dataset(
    dataset,
    adata,
    *,
    random_noise=0.0,
    epochs=200,
    heads=2,
    hidden=32,
    seed=25,
    refinement=False,
    save_h5ad=True,
    output_dir=None,
    min_keep=None,
    max_keep=0.9,
):
    """Run HiGAT filtering for one AnnData; core analysis logic unchanged."""
    torch.manual_seed(seed)
    np.random.seed(seed)

    print(f"========================== Processing dataset: {dataset} ==========")

    if dataset.startswith("PDAC"):
        try:
            print("PDAC: dropping high-res images in adata.uns to reduce memory usage.")
            del adata.uns["spatial"]["PDAC"]["images"]["hires"]
        except Exception:
            pass

    filtered_obs = adata.obs.dropna(subset=["ground_truth"])
    adata = adata[filtered_obs.index, :].copy()
    print(f"After dropping spots with missing ground_truth: {adata.shape}")

    if dataset.startswith("Sample_"):
        if "x_array" in adata.obs.columns and "y_array" in adata.obs.columns:
            adata.obs["array_row"] = adata.obs["x_array"]
            adata.obs["array_col"] = adata.obs["y_array"]
            spatial_coord = adata.obs[["array_col", "array_row"]].to_numpy().astype(float)
            adata.obsm["spatial"] = spatial_coord

    if output_dir is None:
        save_path = f"./output/random_noise_{random_noise}/{dataset}/"
    else:
        save_path = output_dir if output_dir.endswith(("/", "\\")) else output_dir + os.sep
    usa.mk_dir(save_path)
    mk_dir(save_path)

    # --- Preprocessing (HVG selection for GAT input) ---
    sc.pp.filter_cells(adata, min_genes=1)
    sc.pp.filter_genes(adata, min_cells=1)
    adata.X = adata.X.astype(np.float32)
    sc.pp.normalize_per_cell(adata, counts_per_cell_after=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    adata = adata[:, adata.var["highly_variable"]].copy()

    # --- Boundary-aware label noise ---
    adata = add_boundary_noise_by_neighbor_disagreement(
        adata,
        random_noise=random_noise,
        n_neighbors=6,
        strong_boundary_tau=0.5,
        seed=42,
    )

    # --- Spatial graph + train ---
    graph_data = build_spatial_graph(adata)

    in_channels = adata.n_vars
    out_channels = len(adata.obs["true_region"].unique())
    print(f"Initializing model: in_channels={in_channels}, out_channels={out_channels}")

    model = RobustSpatialGNN(
        in_channels=in_channels,
        hidden_channels=hidden,
        out_channels=out_channels,
        heads=heads,
    )

    print("Training model...")
    trained_model = train_model(model, graph_data, epochs=epochs, save_path=save_path)
    print("Training finished.")

    # --- Adaptive confidence threshold ---
    embedding, _, pred_labels, confidences, eval_mask = extract_reliable_spots(
        trained_model, graph_data, min_confidence=0.0, eval_set="all"
    )
    if min_keep is None:
        if dataset == "Sample_S2_rep1_PA":
            print("CRC dataset: raising min_keep to increase spot retention.")
            min_keep = 0.6
        else:
            min_keep = 0.4

    min_confidence, auto_keep_ratio, threshold_method = auto_confidence_threshold_by_knee(
        confidences, min_keep=min_keep, max_keep=max_keep
    )
    eval_spot_ids = graph_data.spot_id[eval_mask].numpy()
    confident_spots = eval_spot_ids[confidences >= min_confidence]
    actual_keep_ratio = len(confident_spots) / len(confidences)
    print(
        f"Auto threshold ({threshold_method}): knee={min_confidence:.4f}, "
        f"auto_keep_ratio={auto_keep_ratio:.2%}, "
        f"kept={len(confident_spots)}/{len(confidences)} "
        f"(actual_keep_ratio={actual_keep_ratio:.2%})"
    )
    plot_confidence_sorted_knee_figure(
        confidences,
        min_confidence,
        threshold_method,
        save_path,
        dataset,
        random_noise,
        actual_keep_ratio,
    )

    adata.obs["pred_labels"] = -1
    adata.obs.loc[adata.obs.index, "pred_labels"] = pred_labels

    if refinement:
        print("Applying SpaGCN-style spatial label refinement...")
        x = adata.obs["array_row"].tolist()
        y = adata.obs["array_col"].tolist()
        X = np.array([x, y]).T.astype(np.float32)
        adj_2d = usa.pairwise_distance(X)
        adata.obs["refined_region"] = usa.refine(
            adata.obs.index.tolist(),
            pred=adata.obs["pred_labels"].tolist(),
            dis=adj_2d,
        )
    else:
        adata.obs["refined_region"] = adata.obs["pred_labels"]

    adata.obsm["embedding"] = embedding
    potential_errors, neighbor_agreement = detect_label_errors(
        trained_model, graph_data, graph_data.y.numpy(), eval_set="test"
    )
    adata.obs["model_confidence"] = 0.0
    adata.obs["model_confidence"] = confidences
    adata.obs["high_confidence"] = False
    adata.obs.loc[adata.obs.index[confident_spots], "high_confidence"] = True
    adata.obs["potential_error"] = False
    adata.obs.loc[adata.obs.index[potential_errors], "potential_error"] = True

    # --- Metrics / plots ---
    metrics = plot_spatial_panel_and_umap_comparison(
        adata,
        dataset,
        epochs,
        min_confidence,
        confident_spots,
        save_path,
        noise_ratio=random_noise,
    )

    adata_filtered = adata[adata.obs["high_confidence"] == True, :]
    metrics["Fine_or_not"] = refinement
    metrics["n_high_confident"] = len(confident_spots)
    metrics["pertentage"] = f"{len(confident_spots) / adata.n_obs:.1%}"
    metrics["spot_filter"] = adata.n_obs - len(confident_spots)
    metrics["n_clusters_raw"] = len(set(adata.obs["ground_truth"].values))
    metrics["shape_raw"] = str(adata.shape)
    metrics["n_clusters_filter"] = len(set(adata_filtered.obs["ground_truth"].values))
    metrics["shape_adata_filter"] = str(adata_filtered.shape)
    df = pd.DataFrame([metrics])
    df.to_csv(f"{save_path}/all_result_combined.csv")
    print(f"Metrics saved to: {save_path}/all_result_combined.csv")

    adata.uns["Metric_scores"] = metrics

    if save_h5ad:
        adata.write(f"{save_path}{dataset}_HiGAT.h5ad", compression="gzip")
        print(f"Analysis results saved to '{save_path}{dataset}_HiGAT.h5ad'")
    else:
        print("Skipping h5ad export (--no-save-h5ad).")

    return metrics


def main():
    args = parse_args()

    if args.input_h5ad is None and args.data_dir is None:
        # Demo default: examples/DLPFC_151673/DLPFC_151673.h5ad if present
        demo = os.path.join("examples", "DLPFC_151673", "DLPFC_151673.h5ad")
        if os.path.isfile(demo):
            args.input_h5ad = demo
            print(f"No --input-h5ad/--data-dir given; using demo: {demo}")
        else:
            raise SystemExit(
                "Provide --input-h5ad PATH or --data-dir DIR.\n"
                "Example:\n"
                "  python run_higat_apa.py "
                "--input-h5ad examples/DLPFC_151673/DLPFC_151673.h5ad "
                "--dataset DLPFC_151673"
            )

    if args.input_h5ad is not None:
        adata0, _ = usa.load_adata_from_h5ad(args.input_h5ad)
    else:
        adata0, _ = usa.get_PA_adata(args.dataset, data_dir=args.data_dir)

    for random_noise in args.random_noise:
        # Fresh copy per noise level (avoid mutating shared AnnData)
        adata = adata0.copy()
        run_one_dataset(
            dataset=args.dataset,
            adata=adata,
            random_noise=random_noise,
            epochs=args.epochs,
            heads=args.heads,
            hidden=args.hidden,
            seed=args.seed,
            refinement=args.refinement,
            save_h5ad=not args.no_save_h5ad,
            output_dir=args.output_dir,
            min_keep=args.min_keep,
            max_keep=args.max_keep,
        )


if __name__ == "__main__":
    main()
