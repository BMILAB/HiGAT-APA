"""HiGAT-APA: boundary-aware noise injection and adaptive confidence filtering.

Package layout
--------------
data          : spatial graph construction, boundary noise injection
data_loader   : APA AnnData loading, spatial label refinement
model         : 2-layer GAT (RobustSpatialGNN)
loss          : CE + attention-weighted spatial consistency
train         : training loop
confidence    : knee threshold, reliable spot extraction, error detection
visualize     : confidence curve and spatial comparison plots
metrics       : clustering/classification evaluation
"""

from higat_apa.data import build_spatial_graph, add_boundary_noise_by_neighbor_disagreement
from higat_apa.model import RobustSpatialGNN
from higat_apa.loss import UncertaintyAwareLoss
from higat_apa.train import train_model
from higat_apa.confidence import (
    extract_reliable_spots,
    auto_confidence_threshold_by_knee,
    detect_label_errors,
)
from higat_apa.visualize import plot_confidence_sorted_knee_figure, plot_spatial_panel_and_umap_comparison

__all__ = [
    "build_spatial_graph",
    "add_boundary_noise_by_neighbor_disagreement",
    "RobustSpatialGNN",
    "UncertaintyAwareLoss",
    "train_model",
    "extract_reliable_spots",
    "auto_confidence_threshold_by_knee",
    "detect_label_errors",
    "plot_confidence_sorted_knee_figure",
    "plot_spatial_panel_and_umap_comparison",
]
