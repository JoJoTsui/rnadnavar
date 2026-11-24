"""Fit an isolated final layer on approved weak Reference controls."""

import copy
import math
import torch
from torch import nn
from torch.nn import functional as F


def fit_final_layer(layer, fit_features):
    if not isinstance(layer, nn.Linear):
        raise TypeError("layer must be torch.nn.Linear")
    if layer.out_features != 3:
        raise ValueError("layer must have exactly three outputs")
    if not isinstance(fit_features, torch.Tensor):
        raise TypeError("fit_features must be a torch.Tensor")
    if fit_features.ndim != 2 or fit_features.numel() == 0:
        raise ValueError("fit_features must be a nonempty rank-2 tensor")
    if not torch.is_floating_point(fit_features):
        raise TypeError("fit_features must have a floating dtype")
    if fit_features.requires_grad or fit_features.grad_fn is not None:
        raise ValueError("fit_features must be detached")
    if (fit_features.shape[1] != layer.in_features or
            fit_features.dtype != layer.weight.dtype or
            fit_features.device != layer.weight.device):
        raise ValueError("fit_features must match layer width, dtype, and device")
    if not torch.isfinite(fit_features).all().item():
        raise ValueError("fit_features must contain only finite values")

    trained = copy.deepcopy(layer).requires_grad_(True)
    params = list(trained.parameters())
    for parameter in params:
        parameter.grad = None
    x = fit_features.detach()
    targets = torch.zeros(x.shape[0], dtype=torch.long, device=x.device)
    initial = [p.detach().double().clone() for p in params]
    optimizer = torch.optim.SGD(params, lr=0.01, momentum=0.0, weight_decay=0.0)

    with torch.no_grad():
        pre_loss = float(F.cross_entropy(trained(x), targets, reduction="mean"))
    first_gradient_norm = 0.0

    for step in range(10):
        optimizer.zero_grad(set_to_none=True)
        loss = F.cross_entropy(trained(x), targets, reduction="mean")
        loss.backward()
        if step == 0:
            gradients = torch.cat([
                p.grad.detach().double().reshape(-1) for p in params
            ])
            first_gradient_norm = float(torch.linalg.vector_norm(gradients).item())
        optimizer.step()

    with torch.no_grad():
        post_loss = float(F.cross_entropy(trained(x), targets, reduction="mean"))
    delta = torch.cat([
        (p.detach().double() - q).reshape(-1)
        for p, q in zip(params, initial)
    ])
    delta_l2 = float(torch.linalg.vector_norm(delta).item())
    delta_max = float(delta.abs().max().item())
    if not all(map(math.isfinite, (
        pre_loss, post_loss, first_gradient_norm, delta_l2, delta_max
    ))):
        raise RuntimeError("training produced non-finite diagnostics")

    return trained, {
        "pre_loss": pre_loss,
        "post_loss": post_loss,
        "first_gradient_norm": first_gradient_norm,
        "parameter_delta_l2": delta_l2,
        "parameter_delta_max": delta_max,
        "updates": 10,
        "learning_rate": 0.01,
        "fit_rows": int(x.shape[0]),
    }
