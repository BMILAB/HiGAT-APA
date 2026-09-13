"""Confidence extraction, adaptive thresholding, and label-error detection."""

import numpy as np
import torch
import torch.nn.functional as F


def extract_reliable_spots(model, data, min_confidence=0.8, eval_set='test'):
    """
    Extract predictions and max-softmax confidence on a specified node subset.

    Parameters
    ----------
    eval_set : str
        One of 'train', 'val', 'test', or 'all' (all nodes).

    Returns
    -------
    embedding, confident_spots, pred_labels, max_probs, mask
    """
    model.eval()
    with torch.no_grad():
        logits = model(data)
        probs = torch.softmax(logits, dim=1)

        if eval_set == 'train':
            mask = data.train_mask
        elif eval_set == 'val':
            mask = data.val_mask
        elif eval_set == 'test':
            mask = data.test_mask
        else:
            mask = torch.ones(data.num_nodes, dtype=bool)

        max_probs, pred_labels = torch.max(probs[mask], dim=1)

        confident_mask = max_probs > min_confidence
        confident_spots = data.spot_id[mask][confident_mask].numpy()

        embedding = logits[mask].data.cpu().numpy()

        return embedding, confident_spots, pred_labels.numpy(), max_probs.numpy(), mask


def auto_confidence_threshold_by_knee(confidences, min_keep=0.4, max_keep=0.9):
    """
    Select a confidence threshold via knee (elbow) detection on the sorted curve.

    Spots are sorted by descending confidence; the knee is the point of maximum
    deviation from the diagonal on the normalized curve. If the implied keep
    ratio falls outside [min_keep, max_keep], or the curve is too flat, falls
    back to a quantile-based threshold.

    Returns
    -------
    threshold, auto_keep_ratio, method
        method is 'knee' or 'fallback_quantile'.
    """
    conf = np.asarray(confidences, dtype=np.float32)
    if conf.size == 0:
        return 0.0, 0.0, "fallback_quantile"

    min_keep = float(np.clip(min_keep, 0.0, 1.0))
    max_keep = float(np.clip(max_keep, 0.0, 1.0))
    if min_keep > max_keep:
        min_keep, max_keep = max_keep, min_keep

    n = conf.size
    conf_sorted = np.sort(conf)[::-1]
    x = np.linspace(0.0, 1.0, n, dtype=np.float32)
    y_min, y_max = float(conf_sorted[-1]), float(conf_sorted[0])
    y_range = y_max - y_min

    if n < 10 or y_range < 1e-8:
        auto_keep_ratio = float((min_keep + max_keep) / 2.0)
        q = 1.0 - auto_keep_ratio
        threshold = float(np.quantile(conf, q))
        return threshold, auto_keep_ratio, "fallback_quantile"

    y = (conf_sorted - y_min) / (y_range + 1e-12)
    # Knee = point of maximum deviation from the diagonal on the normalized curve
    deviation = y - (1.0 - x)
    knee_idx = int(np.argmax(deviation))
    auto_keep_ratio = float((knee_idx + 1) / n)

    if (auto_keep_ratio < min_keep) or (auto_keep_ratio > max_keep):
        auto_keep_ratio = float((min_keep + max_keep) / 2.0)
        q = 1.0 - auto_keep_ratio
        threshold = float(np.quantile(conf, q))
        return threshold, auto_keep_ratio, "fallback_quantile"

    threshold = float(conf_sorted[knee_idx])
    return threshold, auto_keep_ratio, "knee"


def detect_label_errors(
    model,
    data,
    noisy_labels,
    eval_set='test',
    confidence_threshold=0.9,
    agreement_threshold=0.7,
):
    """
    Flag spots where model prediction disagrees with noisy labels but confidence
    and attention-weighted neighbor agreement are both high.

    Returns indices of potential mislabeled spots and per-spot neighbor agreement.
    """
    model.eval()
    with torch.no_grad():
        logits = model(data)
        probs = F.softmax(logits, dim=1)
        preds = logits.argmax(dim=1).numpy()
        confidences = probs.max(dim=1)[0].numpy()

        if eval_set == 'train':
            mask = data.train_mask.numpy()
        elif eval_set == 'val':
            mask = data.val_mask.numpy()
        elif eval_set == 'test':
            mask = data.test_mask.numpy()
        else:
            mask = np.ones(data.num_nodes, dtype=bool)

        if model.attention_weights is not None:
            edge_index, att_scores = model.attention_weights
            src, dst = edge_index.numpy()

            neighbor_agreement = np.zeros(data.num_nodes)
            for i in range(len(src)):
                if preds[src[i]] == preds[dst[i]]:
                    neighbor_agreement[src[i]] += att_scores[i].item()
                    neighbor_agreement[dst[i]] += att_scores[i].item()

            if neighbor_agreement.max() > 0:
                neighbor_agreement /= neighbor_agreement.max()
            else:
                neighbor_agreement = np.zeros(data.num_nodes)
        else:
            neighbor_agreement = np.zeros(data.num_nodes)

        label_disagreement = (preds != noisy_labels)
        high_confidence = (confidences > confidence_threshold)
        high_agreement = (neighbor_agreement > agreement_threshold)

        potential_errors = np.where(mask & label_disagreement & high_confidence & high_agreement)[0]

        return potential_errors, neighbor_agreement
