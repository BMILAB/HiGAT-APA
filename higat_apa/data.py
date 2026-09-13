"""Spatial graph construction and boundary-aware label noise injection."""

import numpy as np
import scipy
import torch
from sklearn.neighbors import kneighbors_graph
from sklearn.preprocessing import LabelEncoder
from torch_geometric.data import Data


def build_spatial_graph(adata, train_ratio=0.6, val_ratio=0.2, test_ratio=0.2):
    """
    Build a KNN spatial graph and split nodes into train/val/test masks.

    Constructs a PyG Data object with gene expression (x), spatial edges,
    noisy labels (y), true labels, and spatial coordinates.
    """
    print("=========== Graph construction: KNN spatial graph =============")
    # KNN graph on spatial coordinates (6 neighbors, Visium-style hexagonal layout)
    distances = kneighbors_graph(adata.obsm['spatial'], n_neighbors=6, mode='distance')
    adata.obsp['spatial_connectivities'] = distances
    adata.obsp['spatial_distances'] = distances.copy()

    edge_index = adata.obsp['spatial_connectivities'].nonzero()

    if len(edge_index[0]) == 0:
        raise ValueError("Spatial graph has no edges; check spatial coordinates.")

    if scipy.sparse.issparse(adata.obsp['spatial_distances']):
        edge_distances = adata.obsp['spatial_distances'].data
    else:
        edge_distances = np.ones(len(edge_index[0]))

    n_nodes = adata.n_obs
    indices = np.random.permutation(n_nodes)

    # Random 60/20/20 split for training, validation, and held-out evaluation
    train_end = int(train_ratio * n_nodes)
    val_end = train_end + int(val_ratio * n_nodes)

    train_mask = np.zeros(n_nodes, dtype=bool)
    val_mask = np.zeros(n_nodes, dtype=bool)
    test_mask = np.zeros(n_nodes, dtype=bool)

    train_mask[indices[:train_end]] = True
    val_mask[indices[train_end:val_end]] = True
    test_mask[indices[val_end:]] = True

    data = Data(
        x=torch.tensor(adata.X, dtype=torch.float),
        edge_index=torch.tensor(np.vstack(edge_index), dtype=torch.long),
        edge_attr=torch.tensor(edge_distances, dtype=torch.float).unsqueeze(1),
        y=torch.tensor(LabelEncoder().fit_transform(adata.obs['noisy_region']), dtype=torch.long),
        spatial_coords=torch.tensor(adata.obsm['spatial'], dtype=torch.float),
        # true_labels kept for evaluation only (not used in loss)
        true_labels=torch.tensor(LabelEncoder().fit_transform(adata.obs['true_region']), dtype=torch.long),
        train_mask=torch.tensor(train_mask),
        val_mask=torch.tensor(val_mask),
        test_mask=torch.tensor(test_mask)
    )

    data.spot_id = torch.arange(adata.n_obs)

    print(f"Built spatial graph: {data.num_nodes} nodes, {data.num_edges} edges")
    print(
        f"Split sizes — train: {train_mask.sum()}, "
        f"val: {val_mask.sum()}, test: {test_mask.sum()}"
    )
    return data


def add_boundary_noise_by_neighbor_disagreement(
    adata,
    random_noise,
    n_neighbors=6,
    strong_boundary_tau=0.5,
    seed=2,
):
    """
    Inject label noise preferentially at spatial boundaries.

    Boundary score is the fraction of KNN neighbors with discordant labels.
    Noise flips are sampled first from strong-boundary spots (score >= tau),
    then supplemented by highest boundary scores until the target flip count
    (random_noise * n_spots) is reached. Flipped labels are randomly drawn
    from all classes except the original.
    """
    print(f"Injecting boundary-aware label noise; noise_ratio={random_noise}")
    if "ground_truth" not in adata.obs.columns:
        raise ValueError("adata.obs is missing 'ground_truth'; cannot inject boundary noise.")

    le = LabelEncoder()
    true_labels = le.fit_transform(adata.obs["ground_truth"].astype(str))
    adata.obs["true_region"] = true_labels
    noisy_labels = true_labels.copy()
    n_spots = adata.shape[0]
    n_classes = len(le.classes_)

    if random_noise <= 0 or n_spots == 0 or n_classes <= 1:
        adata.obs["noisy_region"] = le.classes_[noisy_labels]
        print("noise_ratio <= 0 or too few classes; skipping label flips.")
        return adata

    knn_graph = kneighbors_graph(adata.obsm["spatial"], n_neighbors=n_neighbors, mode="connectivity")
    indptr = knn_graph.indptr
    indices = knn_graph.indices

    # Boundary score = fraction of KNN neighbors with a different label (0=interior, 1=boundary)
    boundary_scores = np.zeros(n_spots, dtype=np.float64)
    for i in range(n_spots):
        nbrs = indices[indptr[i]:indptr[i + 1]]
        if nbrs.size == 0:
            boundary_scores[i] = 0.0
            continue
        boundary_scores[i] = np.mean(true_labels[nbrs] != true_labels[i])
    adata.obs["boundary_score"] = boundary_scores
    adata.obs["is_boundary"] = boundary_scores >= strong_boundary_tau

    n_flip = min(int(round(random_noise * n_spots)), n_spots)
    rng = np.random.default_rng(seed)

    # Priority 1: flip labels at strong boundaries (score >= tau)
    strong_boundary_idx = np.where(boundary_scores >= strong_boundary_tau)[0]
    if strong_boundary_idx.size > 0:
        n_from_strong = min(n_flip, strong_boundary_idx.size)
        flip_indices = rng.choice(strong_boundary_idx, size=n_from_strong, replace=False)
    else:
        n_from_strong = 0
        flip_indices = np.array([], dtype=np.int64)

    remaining = n_flip - n_from_strong
    if remaining > 0:
        # Priority 2: fill remaining flips from highest boundary scores
        all_idx = np.arange(n_spots)
        unused_idx = np.setdiff1d(all_idx, flip_indices, assume_unique=False)
        if unused_idx.size > 0:
            sort_order = np.argsort(-boundary_scores[unused_idx])
            add_idx = unused_idx[sort_order[:remaining]]
            flip_indices = np.concatenate([flip_indices, add_idx])

    for idx in flip_indices:
        candidate_labels = np.setdiff1d(np.arange(n_classes), [true_labels[idx]])
        if candidate_labels.size > 0:
            noisy_labels[idx] = rng.choice(candidate_labels)

    adata.obs["noisy_region"] = le.classes_[noisy_labels]
    adata.obs["is_flipped_noise"] = False
    if flip_indices.size > 0:
        adata.obs.iloc[flip_indices, adata.obs.columns.get_loc("is_flipped_noise")] = True
    adata.uns["noise_ratio"] = float(random_noise)
    print(
        f"Boundary noise done: n_flip={n_flip}, "
        f"strong_boundary_tau={strong_boundary_tau}, "
        f"n_strong_boundary={strong_boundary_idx.size}, "
        f"mean_boundary_score={boundary_scores.mean():.3f}, "
        f"mean_boundary_score_flipped="
        f"{boundary_scores[flip_indices].mean() if n_flip > 0 else 0.0:.3f}"
    )
    return adata
