"""Visualization of confidence curves and spatial prediction results."""

import os
import re

import matplotlib.colors as clr
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

from . import metrics as eval_metrics

newcmp = clr.LinearSegmentedColormap.from_list(
    "pink_green", ["#3AB370", "#EAE7CC", "#FD1593"], N=256
)


def plot_confidence_sorted_knee_figure(
    confidences,
    threshold_used,
    threshold_method,
    save_path,
    dataset,
    random_noise,
    actual_keep_ratio,
):
    """
    Plot descending confidence curve with knee point and applied threshold markers.
    """
    conf = np.asarray(confidences, dtype=np.float64)
    n = conf.size
    if n == 0:
        return

    conf_sorted = np.sort(conf)[::-1]
    ranks = np.arange(1, n + 1, dtype=np.int32)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(ranks, conf_sorted, color="steelblue", lw=1.2, label="confidence ")

    x_norm = np.linspace(0.0, 1.0, n, dtype=np.float64)
    y_min, y_max = float(conf_sorted[-1]), float(conf_sorted[0])
    y_range = y_max - y_min
    knee_rank = None
    knee_y = None
    if n >= 10 and y_range >= 1e-8:
        y_norm = (conf_sorted - y_min) / (y_range + 1e-12)
        deviation = y_norm - (1.0 - x_norm)
        knee_idx = int(np.argmax(deviation))
        knee_rank = knee_idx + 1
        knee_y = float(conf_sorted[knee_idx])
        knee_label = "knee (elbow)"
        if threshold_method == "fallback_quantile":
            knee_label = "raw_knee(Not Adopted)"
            print(
                f"***************** {dataset} | random_noise={random_noise}: "
                f"raw knee not adopted (using fallback quantile) *****************"
            )
        ax.scatter(
            [knee_rank],
            [knee_y],
            color="crimson",
            s=70,
            zorder=6,
            edgecolors="white",
            linewidths=0.8,
            label=knee_label,
        )

    ax.axhline(
        threshold_used,
        color="darkgreen",
        ls="--",
        lw=1.3,
        label=f"threshold_used={threshold_used:.4f}",
    )
    n_kept = int(np.sum(conf >= threshold_used))
    if 0 < n_kept <= n:
        ax.axvline(n_kept, color="darkgreen", ls=":", lw=1.1, alpha=0.85, label=f"n_kept={n_kept}")
        selected_rank = n_kept
        selected_y = float(conf_sorted[selected_rank - 1])
        selected_label = "selected_threshold"
        if threshold_method == "fallback_quantile":
            selected_label = "selected_threshold(Adopted)"
        ax.scatter(
            [selected_rank],
            [selected_y],
            color="darkgreen",
            s=80,
            marker="o",
            zorder=7,
            edgecolors="white",
            linewidths=0.8,
            label=selected_label,
        )

    ax.set_ylabel("max softmax probability")
    ax.set_title(
        f"{dataset} | random_noise={random_noise} | {threshold_method} | "
        f"actual_keep_ratio={actual_keep_ratio:.1%}"
    )
    ax.legend(loc="best", fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    out_path = os.path.join(
        save_path, f"{dataset}_confidence_sorted_knee_noise{random_noise}.png"
    )
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Confidence knee plot saved: {out_path}")


def plot_spatial_panel_and_umap_comparison(
    adata,
    dataset,
    Epochs,
    min_confidence,
    confident_spots,
    save_path='./',
    noise_ratio=None,
):
    """
    Generate a 2x2 spatial panel (ground truth, noisy labels, filtered ground truth,
    filtered predictions) plus before/after UMAP comparison.

    Computes clustering and classification metrics before and after confidence
    filtering and returns a metrics dictionary.
    """
    spot_size = 220
    if re.match(r'^(15|DMG|GBM)', dataset):
        spot_size = 100
    fig, axes = plt.subplots(2, 2, figsize=(16, 10))
    plt.rcParams.update({
        'font.size': 14,
        'axes.titlesize': 20,
        'axes.labelsize': 14,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
    })

    adata.obs['pred_labels'] = adata.obs['pred_labels'].astype('category')
    adata.obs['noisy_region'] = adata.obs['noisy_region'].astype('category')
    adata.obs['refined_region'] = adata.obs['refined_region'].astype('category')

    confident_mask = np.zeros(adata.n_obs, dtype=bool)
    confident_mask[confident_spots] = True
    adata.obs['high_confidence'] = confident_mask
    error_mask = np.zeros(adata.n_obs, dtype=bool)

    predict_df = pd.DataFrame()
    predict_df['spot'] = adata.obs_names.values
    predict_df['ground_truth'] = adata.obs['true_region'].values
    predict_df['pred'] = adata.obs['refined_region'].values
    ari, nmi, ami = eval_metrics.calculate_cluster_extra(predict_df['pred'], predict_df['ground_truth'])
    if len(np.unique(predict_df['pred'])) == 1:
        asw = 0
        ch = 0
        dbi = 0
    else:
        asw, ch, dbi = eval_metrics.calculate_cluster_inner(
            adata.obsm['embedding'], predict_df['pred']
        )
    metrics_str = (
        f"Clustering metrics (after refinement): Dataset: {dataset}\t"
        f"ARI: {ari:.3f}\tNMI: {nmi:.3f}\tAMI: {ami:.3f}\t"
        f"SC: {asw:.3f}\tCH: {ch:.3f}\tDBI: {dbi:.3f}"
    )
    print(metrics_str)
    accuracy, precision, recall, f1 = eval_metrics.cal_classfiy_metrics(
        predict_df['ground_truth'], predict_df['pred']
    )
    print(
        f"Classification metrics (after refinement): "
        f"Accuracy: {accuracy:.4f}, Precision: {precision:.4f}, "
        f"Recall: {recall:.4f}, F1 Score: {f1:.4f}"
    )

    sc.pp.neighbors(adata, use_rep='embedding'.format())
    sc.tl.umap(adata)
    adata.obs['true_labels'] = adata.obs['true_region'].values
    adata_filtered = adata[adata.obs['high_confidence'] == True, :].copy()
    print(f"After confidence filtering: {adata_filtered.shape}")
    predict_df = pd.DataFrame()
    predict_df['spot'] = adata_filtered.obs_names.values
    predict_df['ground_truth'] = adata_filtered.obs['true_region'].values
    predict_df['pred'] = adata_filtered.obs['refined_region'].values
    ari_filtered, nmi_filtered, ami_filtered = eval_metrics.calculate_cluster_extra(
        predict_df['pred'], predict_df['ground_truth']
    )

    if len(np.unique(predict_df['pred'])) == 1:
        ari_filtered = 0.0
        nmi_filtered = 0.0
        ami_filtered = 0.0
        asw_filtered = np.nan
        ch_filtered = np.nan
        dbi_filtered = np.nan
        print("⚠️ Warning: All predictions are the same class. ARI/NMI/AMI=0, SC/CH/DBI=NaN.")
    elif adata_filtered.shape[0] == 0:
        ari_filtered = np.nan
        nmi_filtered = np.nan
        ami_filtered = np.nan
        asw_filtered = np.nan
        ch_filtered = np.nan
        dbi_filtered = np.nan
        print("⚠️ Warning: No samples after filtering. All metrics set to NaN.")
    else:
        asw_filtered, ch_filtered, dbi_filtered = eval_metrics.calculate_cluster_inner(
            adata_filtered.obsm['embedding'], predict_df['pred']
        )
    accuracy_filtered, precision_filtered, recall_filtered, f1_filtered = eval_metrics.cal_classfiy_metrics(
        predict_df['ground_truth'], predict_df['pred']
    )

    print(
        f"Metrics after filtering: ari_filtered={ari_filtered:.3f}, "
        f"nmi_filtered={nmi_filtered:.3f}, asw_filtered={asw_filtered:.3f}, "
        f"f1_filtered={f1_filtered:.3f}"
    )

    sc.pl.scatter(
        adata, alpha=1, x="x_array", y="y_array", color='ground_truth',
        title='Expert Annotations(Ground)',
        show=False, size=spot_size, ax=axes[0, 0]
    )

    if noise_ratio is None:
        noise_ratio = float(adata.uns.get("noise_ratio", np.nan))
    noisy_title = f'add noisy ({noise_ratio:.0%})' if np.isfinite(noise_ratio) else 'add noisy'
    sc.pl.scatter(
        adata, alpha=1, x="x_array", y="y_array", color='noisy_region',
        title=noisy_title,
        show=False, size=spot_size, ax=axes[0, 1]
    )

    adata.obs['spot_status'] = 'Normal'
    adata.obs.loc[adata.obs['high_confidence'], 'spot_status'] = 'High Confidence'
    adata_filtered = adata[adata.obs['spot_status'] == 'High Confidence', :].copy()
    print(f"Raw shape: {adata.shape}; final filtered shape: {adata_filtered.shape}")
    filter_number = adata.shape[0] - adata_filtered.shape[0]

    sc.pl.scatter(
        adata_filtered, alpha=1, x="x_array", y="y_array", color='ground_truth',
        title=f'(filter={filter_number}),ari={ari_filtered:.3f},sc={asw_filtered:.3f},f1= {f1_filtered:.3f}',
        color_map=newcmp,
        show=False, size=spot_size, ax=axes[1, 0]
    )

    sc.pl.scatter(
        adata_filtered, alpha=1, x="x_array", y="y_array", color='refined_region',
        title=f'(filter={filter_number}),ari={ari_filtered:.3f},sc={asw_filtered:.3f},f1= {f1_filtered:.3f}',
        color_map=newcmp,
        show=False, size=spot_size, ax=axes[1, 1]
    )

    metrics = {
        'Dataset': dataset,
        'epoch': Epochs,
        "ARI": float(f"{ari:.3f}"),
        "NMI": float(f"{nmi:.3f}"),
        "AMI": float(f"{ami:.3f}"),
        "ASW": float(f"{asw:.3f}"),
        "CH": float(f"{ch:.3f}"),
        "DBI": float(f"{dbi:.3f}"),
        "Accuracy": float(f"{accuracy:.3f}"),
        "Precision": float(f"{precision:.3f}"),
        "Recall": float(f"{recall:.3f}"),
        "F1": float(f"{f1:.3f}"),
        "ARI_r": float(f"{ari_filtered:.3f}"),
        "NMI_r": float(f"{nmi_filtered:.3f}"),
        "AMI_r": float(f"{ami_filtered:.3f}"),
        "ASW_r": float(f"{asw_filtered:.3f}"),
        "CH_r": float(f"{ch_filtered:.3f}"),
        "DBI_r": float(f"{dbi_filtered:.3f}"),
        "Accuracy_r": float(f"{accuracy_filtered:.3f}"),
        "Precision_r": float(f"{precision_filtered:.3f}"),
        "Recall_r": float(f"{recall_filtered:.3f}"),
        "F1_r": float(f"{f1_filtered:.3f}")
    }

    if adata_filtered.shape[0] > 1:
        plt.suptitle(f"HiGAT_{dataset},confidence={min_confidence}")
        plt.tight_layout()
        plt.subplots_adjust(right=0.9)
        plt.savefig(f'{save_path} spatial_plot_contrast_during_training.png')
        plt.close()

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
        adata.obs['refined_region'] = adata.obs['refined_region'].astype('category')
        unique_labels = adata.obs['refined_region'].cat.categories.tolist()
        colors = sns.color_palette('Set1', n_colors=len(unique_labels))

        sc.pl.umap(adata, color='ground_truth', palette=colors, ax=ax1, show=False)
        ax1.set_title(f'{dataset}_Before Filtering\nARI: {ari:.3f}, SC: {asw:.3f}, F1: {f1:.3f}')

        sc.pl.umap(adata_filtered, color='ground_truth', palette=colors, ax=ax2, show=False)
        ax2.set_title(
            f'{dataset}_After Filtering\nARI: {ari_filtered:.3f}, SC: {asw_filtered:.3f}, '
            f'F1: {f1_filtered:.3f}'
        )

        plt.tight_layout()
        plt.subplots_adjust(right=0.9)
        plt.savefig(f'{save_path}/pred_label_filter_comparison_umap.png', dpi=300, bbox_inches='tight')
        plt.close()
        return metrics
