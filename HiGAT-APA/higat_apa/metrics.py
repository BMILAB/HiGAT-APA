"""Clustering and classification evaluation metrics used by HiGAT-APA."""

import numpy as np
import pandas as pd
from sklearn.metrics import (
    accuracy_score,
    adjusted_mutual_info_score,
    adjusted_rand_score,
    calinski_harabasz_score,
    davies_bouldin_score,
    f1_score,
    normalized_mutual_info_score,
    precision_score,
    recall_score,
    silhouette_score,
)


def calculate_cluster_inner(X, labels_pred):
    """
    Compute internal clustering metrics on embedding space.

    Returns silhouette coefficient (SC/ASW), Calinski-Harabasz (CH),
    and Davies-Bouldin (DBI) scores.
    """
    if len(np.unique(labels_pred)) == 1:
        sc = 0
    else:
        sc = silhouette_score(X, labels_pred)
    ch = calinski_harabasz_score(X, labels_pred)
    dbi = davies_bouldin_score(X, labels_pred)
    return sc, ch, dbi


def calculate_cluster_extra(pred, labels=None):
    """
    Compute external clustering metrics against ground-truth labels.

    Returns adjusted Rand index (ARI), normalized mutual information (NMI),
    and adjusted mutual information (AMI).
    """
    if labels is not None:
        label_df = pd.DataFrame({"True": labels, "Pred": pred}).dropna()
        ari = adjusted_rand_score(label_df["True"], label_df["Pred"])
        nmi = normalized_mutual_info_score(label_df["True"], label_df["Pred"])
        ami = adjusted_mutual_info_score(label_df["True"], label_df["Pred"])
    return ari, nmi, ami


def cal_classfiy_metrics(true_labels, refined_labels):
    """
    Compute weighted classification metrics.

    Returns accuracy, precision, recall, and F1 score.
    """
    accuracy = accuracy_score(true_labels, refined_labels)
    precision = precision_score(true_labels, refined_labels, average='weighted')
    recall = recall_score(true_labels, refined_labels, average='weighted')
    f1 = f1_score(true_labels, refined_labels, average='weighted')
    return accuracy, precision, recall, f1
