"""Frozen-logit residual for the exploratory fragment comparison."""

import torch


def fit_residual(margins, features, targets):
    """Fit a fixed, class-balanced correction over frozen Somatic margins."""
    margins = margins.detach().cpu()
    features = features.detach().cpu()
    targets = targets.detach().cpu()

    n_features = features.shape[1]
    target_indices = targets.to(torch.long)

    class_counts = torch.bincount(target_indices, minlength=2).to(torch.float64)
    sample_weights = 0.5 / class_counts[target_indices]

    coefficients = torch.nn.Parameter(
        torch.zeros(n_features, dtype=torch.float64, device="cpu")
    )
    bias = torch.nn.Parameter(torch.zeros((), dtype=torch.float64, device="cpu"))

    optimizer = torch.optim.Adam([coefficients, bias], lr=0.03)

    for _ in range(160):
        optimizer.zero_grad()

        logits = margins + features @ coefficients + bias
        cross_entropy = torch.nn.functional.binary_cross_entropy_with_logits(
            logits, targets, reduction="none"
        )
        loss = (cross_entropy * sample_weights).sum()
        loss = loss + 0.1 * (
            coefficients.square().sum() + bias.square()
        )

        loss.backward()
        optimizer.step()

    return {
        "coefficients": coefficients.detach().cpu().tolist(),
        "bias": bias.detach().item(),
    }


def predict_margin(margins, features, result):
    """Apply the learned Somatic-only correction without mutating inputs."""
    margins = margins.detach().cpu()
    features = features.detach().cpu()

    coefficients = torch.tensor(
        result["coefficients"], dtype=torch.float64, device="cpu"
    )
    bias = torch.tensor(result["bias"], dtype=torch.float64, device="cpu")

    return margins + features @ coefficients + bias
