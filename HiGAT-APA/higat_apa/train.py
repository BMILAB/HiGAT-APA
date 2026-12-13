"""Model training loop."""

import torch

from higat_apa.loss import UncertaintyAwareLoss


def train_model(model, data, epochs=100, lr=0.01, save_path='./'):
    """
    Train RobustSpatialGNN with UncertaintyAwareLoss on the training mask.
    """
    optimizer = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=5e-4)
    loss_fn = UncertaintyAwareLoss(alpha=0.2)

    model.train()

    for epoch in range(epochs):
        optimizer.zero_grad()
        out = model(data)

        att_weights = model.attention_weights

        loss = loss_fn(out, data.y, att_weights, data.train_mask)
        loss.backward()
        optimizer.step()

        with torch.no_grad():
            model.eval()
            val_out = model(data)
            val_loss = loss_fn(out, data.y, att_weights, data.val_mask)
            model.train()

        if (epoch + 1) % 10 == 0:
            print(f'Epoch {epoch + 1}/{epochs}, Train Loss: {loss.item():.4f}, Val Loss: {val_loss.item():.4f}')

    return model
