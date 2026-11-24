"""Fit a copied classifier with locus-weighted Germline and teacher anchors."""

from copy import deepcopy

import torch
from torch import nn
from torch.nn import functional as F


def fit_anchored_layer(layer, features, locus_weights, anchor_features):
    """Run the locked 20-step optimization on a copied three-class layer."""
    if not isinstance(layer, nn.Linear) or layer.out_features != 3:
        raise ValueError("a three-class linear layer is required")
    features, anchor_features = features.detach(), anchor_features.detach()
    for values in (features, anchor_features):
        if (values.ndim != 2 or values.shape[0] == 0 or values.shape[1] != layer.in_features
                or values.dtype != layer.weight.dtype or values.device != layer.weight.device
                or not torch.isfinite(values).all()):
            raise ValueError("fit and anchor features must be nonempty, finite and match the layer")
    weights = locus_weights.detach().to(features)
    if (weights.shape != (len(features),) or not torch.isfinite(weights).all()
            or (weights < 0).any() or not torch.isfinite(weights.sum()) or weights.sum() <= 0):
        raise ValueError("locus weights must be finite, nonnegative and have positive sum")
    weights = weights / weights.sum()
    targets = torch.ones(len(features), dtype=torch.long, device=features.device)
    trial = deepcopy(layer).requires_grad_(True)
    optimizer = torch.optim.SGD(trial.parameters(), lr=0.001)

    def centered(values):
        return values - values.mean(dim=1, keepdim=True)

    with torch.no_grad():
        teacher = centered(layer(anchor_features))

    def losses():
        ce = (F.cross_entropy(trial(features), targets, reduction="none") * weights).sum()
        anchor = F.mse_loss(centered(trial(anchor_features)), teacher)
        return ce, anchor, ce + 0.5 * anchor

    with torch.no_grad():
        before = [float(loss) for loss in losses()]
    for _ in range(20):
        optimizer.zero_grad(set_to_none=True)
        loss = losses()[2]
        if not torch.isfinite(loss):
            raise FloatingPointError("nonfinite shallow-normal training loss")
        loss.backward()
        optimizer.step()
    with torch.no_grad():
        after = losses()
        if not torch.isfinite(torch.stack(after)).all():
            raise FloatingPointError("nonfinite final shallow-normal training losses")
    return trial.eval(), {
        "before": dict(zip(("weighted_ce", "anchor_mse", "combined"), before, strict=True)),
        "after": dict(zip(("weighted_ce", "anchor_mse", "combined"), map(float, after), strict=True)),
        "updates": 20, "learning_rate": 0.001, "anchor_weight": 0.5,
    }
