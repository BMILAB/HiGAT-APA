"""Training loss with spatial consistency regularization."""

import torch
import torch.nn as nn
import torch.nn.functional as F


class UncertaintyAwareLoss(nn.Module):
    """
    Cross-entropy loss plus attention-weighted spatial consistency penalty.

    The consistency term encourages neighboring training spots (connected by GAT
    edges) to receive the same predicted label, weighted by attention scores.
    Total loss = CE + alpha * (1 - mean(attention * neighbor_agreement)).
    """

    def __init__(self, alpha=0.2):
        super().__init__()
        self.alpha = alpha

    def forward(self, logits, labels, attention_weights=None, train_mask=None):
        if train_mask is not None:
            train_logits = logits[train_mask]
            train_labels = labels[train_mask]
        ce_loss = F.cross_entropy(train_logits, train_labels)

        if attention_weights is not None and attention_weights[0].numel() > 0:
            edge_index, att_scores = attention_weights
            src, dst = edge_index
            all_preds = logits.argmax(dim=1)
            src_in_train = train_mask[src]
            dst_in_train = train_mask[dst]
            edge_in_train = src_in_train & dst_in_train
            train_edge_index = edge_index[:, edge_in_train]
            train_att_scores = att_scores[edge_in_train]
            train_src, train_dst = train_edge_index
            neighbor_agreement = (all_preds[train_src] == all_preds[train_dst]).float()
            att_weighted_agreement = train_att_scores.squeeze() * neighbor_agreement
            disagreement_penalty = 1 - att_weighted_agreement.mean()

            return ce_loss + self.alpha * disagreement_penalty

        # No attention edges on training subgraph: fall back to CE only
        return ce_loss
