"""Tensorize optional native fragment summaries for matched model inputs."""

from numbers import Integral

import torch


def fragment_inputs(rows, *, use_exact):
    """Preserve read counts and availability in both experimental arms."""
    rows = list(rows)
    available = torch.zeros(len(rows), dtype=torch.bool)
    counts = torch.zeros((len(rows), 5), dtype=torch.float32)
    for i, row in enumerate(rows):
        if row is None:
            continue
        values = list(row)
        if len(values) != 5 or any(isinstance(v, bool) or not isinstance(v, Integral) or v < 0 for v in values):
            raise ValueError("an available summary needs five nonnegative integer counts")
        available[i] = True
        take = 5 if use_exact else 2
        counts[i, :take] = torch.tensor(values[:take], dtype=torch.float32)
    return {"fragment_available": available, "fragment_counts": counts}
