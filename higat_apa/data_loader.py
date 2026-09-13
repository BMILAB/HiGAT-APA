"""Data loading and spatial label refinement utilities for HiGAT-APA."""

import os

import numba
import numpy as np
import pandas as pd
import scanpy as sc
from SpaGCN import euclid_dist


def mk_dir(input_path):
    """Create directory if it does not exist."""
    if not os.path.exists(input_path):
        os.makedirs(input_path)
    return input_path


def pairwise_distance(X):
    """Compute pairwise Euclidean distance matrix for spot coordinates."""
    n = X.shape[0]
    adj = np.empty((n, n), dtype=np.float32)
    for i in numba.prange(n):
        for j in numba.prange(n):
            adj[i][j] = euclid_dist(X[i], X[j])
    return adj


def refine(sample_id, pred, dis, shape="hexagon"):
    """
    Spatial label refinement (SpaGCN-style majority voting among neighbors).

    For each spot, if the predicted label disagrees with most spatial neighbors
    but a neighbor majority exists, replace the prediction with that majority label.
    """
    refined_pred = []
    pred = pd.DataFrame({"pred": pred}, index=sample_id)
    dis_df = pd.DataFrame(dis, index=sample_id, columns=sample_id)
    if shape == "hexagon":
        num_nbs = 6
    elif shape == "square":
        num_nbs = 4
    else:
        print("Shape not recongized, shape='hexagon' for Visium data, 'square' for ST data.")
    for i in range(len(sample_id)):
        index = sample_id[i]
        dis_tmp = dis_df.loc[index, :].sort_values()
        nbs = dis_tmp[0:num_nbs + 1]
        nbs_pred = pred.loc[nbs.index, "pred"]
        self_pred = pred.loc[index, "pred"]
        v_c = nbs_pred.value_counts()
        if (v_c.loc[self_pred] < num_nbs / 2) and (np.max(v_c) > num_nbs / 2):
            refined_pred.append(v_c.idxmax())
        else:
            refined_pred.append(self_pred)
    return refined_pred


def load_adata_from_h5ad(h5ad_path):
    """
    Load APA AnnData from an explicit h5ad path (primary entry for CLI).

    Required:
      - obs['ground_truth']
      - obsm['spatial'] (or array_row/array_col / x_array/y_array to build it)
    """
    h5ad_path = os.path.abspath(h5ad_path)
    if not os.path.isfile(h5ad_path):
        raise FileNotFoundError(f"h5ad not found: {h5ad_path}")

    PA_adata = sc.read(h5ad_path)
    if "ground_truth" not in PA_adata.obs.columns:
        raise ValueError(f"{h5ad_path} must contain obs['ground_truth']")

    if "spatial" not in PA_adata.obsm:
        if {"array_row", "array_col"}.issubset(PA_adata.obs.columns):
            PA_adata.obsm["spatial"] = PA_adata.obs[["array_col", "array_row"]].to_numpy().astype(float)
        elif {"x_array", "y_array"}.issubset(PA_adata.obs.columns):
            PA_adata.obsm["spatial"] = np.stack(
                (PA_adata.obs["x_array"], PA_adata.obs["y_array"]), axis=1
            ).astype(float)
        else:
            raise ValueError(
                f"{h5ad_path} must contain obsm['spatial'] "
                "or obs columns array_row/array_col (or x_array/y_array)"
            )

    n_clusters = len(PA_adata.obs["ground_truth"].dropna().unique())
    print(f"Loaded {h5ad_path}: shape={PA_adata.shape}, n_clusters={n_clusters}")
    return PA_adata, n_clusters


def get_PA_adata(dataset, data_path=None, data_dir=None):
    """
    Load preprocessed APA AnnData by dataset name from a directory.

    Prefer CLI --input-h5ad + load_adata_from_h5ad() for external users.
    This helper resolves {data_dir}/{dataset}.h5ad (and a few legacy layouts).

    Args:
        dataset: dataset name (e.g. DLPFC_151673)
        data_path: deprecated alias of data_dir
        data_dir: directory containing {dataset}.h5ad
    """
    root = data_dir if data_dir is not None else data_path
    if root is None:
        raise ValueError(
            "Provide data_dir (or use load_adata_from_h5ad / --input-h5ad). "
            "No default absolute data path is hardcoded."
        )
    root = os.path.abspath(root)

    # Direct file: {data_dir}/{dataset}.h5ad
    direct = os.path.join(root, f"{dataset}.h5ad")
    if os.path.isfile(direct):
        return load_adata_from_h5ad(direct)

    # Optional nested layouts used in some local archives
    candidates = [
        os.path.join(root, dataset, f"{dataset}.h5ad"),
    ]
    if dataset.startswith("DMG") or dataset.startswith("GBM"):
        sample = dataset[0:4]
        candidates.append(os.path.join(root, "GBM_11", sample, f"{dataset}.h5ad"))
        candidates.append(os.path.join(root, sample, f"{dataset}.h5ad"))
    if dataset.startswith("Sample"):
        sample = dataset[0:9]
        candidates.append(os.path.join(root, "CRC_cancer", sample, f"{dataset}.h5ad"))
        candidates.append(os.path.join(root, sample, f"{dataset}.h5ad"))

    for path in candidates:
        if os.path.isfile(path):
            adata, n_clusters = load_adata_from_h5ad(path)
            if dataset.startswith("Sample") and "spatial" not in adata.obsm:
                if {"x_array", "y_array"}.issubset(adata.obs.columns):
                    adata.obsm["spatial"] = np.stack(
                        (adata.obs["x_array"], adata.obs["y_array"]), axis=1
                    )
            return adata, n_clusters

    raise FileNotFoundError(
        f"Could not find h5ad for dataset={dataset!r} under {root}. "
        f"Tried: {direct} and nested candidates. "
        "Use --input-h5ad to pass an explicit file path."
    )
