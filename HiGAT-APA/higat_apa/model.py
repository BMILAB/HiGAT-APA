"""GAT-based spatial graph neural network for region annotation."""

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import GATConv


class RobustSpatialGNN(nn.Module):
    """
    Two-layer Graph Attention Network for spatial region prediction.

    Layer 1 captures local spatial patterns; layer 2 outputs region logits.
    Attention weights from the second layer are stored for downstream
    spatial consistency loss and label-error detection.
    """

    def __init__(self, in_channels, hidden_channels, out_channels, heads=3):
        super().__init__()
        self.conv1 = GATConv(in_channels, hidden_channels, heads=heads, edge_dim=1)
        self.conv2 = GATConv(heads * hidden_channels, out_channels, heads=1, edge_dim=1)
        self.attention_weights = None

    def forward(self, data):
        x, edge_index, edge_attr = data.x, data.edge_index, data.edge_attr

        x = F.elu(self.conv1(x, edge_index, edge_attr))
        x = F.dropout(x, p=0.5, training=self.training)

        x, (edge_index, attention) = self.conv2(
            x, edge_index, edge_attr, return_attention_weights=True
        )

        self.attention_weights = (edge_index, attention)

        return F.log_softmax(x, dim=1)
