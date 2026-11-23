"""Summarize paired checkpoint decisions on bound WES evidence frames."""

from math import isfinite


MODELS = ("frozen", "control", "treatment")
PAIRS = (("frozen", "control"), ("frozen", "treatment"), ("control", "treatment"))


def checkpoint_decisions(logits):
    """Decode three checkpoint outputs or a shared missing feature."""
    if logits is None:
        return dict.fromkeys(MODELS, False), dict.fromkeys(MODELS)
    if set(logits) != set(MODELS):
        raise ValueError("expected frozen, control, and treatment logits")
    classes, margins = {}, {}
    for model, values in logits.items():
        if len(values) != 3 or any(type(value) not in (int, float) or not isfinite(value)
                                   for value in values):
            raise ValueError(f"invalid class logits for {model}")
        classes[model] = max(range(3), key=values.__getitem__) == 2
        margins[model] = values[2] - max(values[:2])
    return classes, margins


def paired_transitions(rows):
    """Report both directions on an exact-key frame, including unscored keys."""
    keys = [tuple(row["key"]) for row in rows]
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate exact allele within an evaluation frame")

    pairs = {}
    for before, after in PAIRS:
        gains, losses, shifts = [], [], []
        total_before = total_after = 0
        for row in rows:
            calls, margins = row["calls"], row["somatic_margin"]
            b, a = calls[before], calls[after]
            old, new = margins[before], margins[after]
            if (type(b) is not bool or type(a) is not bool
                    or (old is None) != (new is None)
                    or (old is None and (b or a))
                    or any(m is not None and (type(m) not in (int, float) or not isfinite(m))
                           for m in (old, new))):
                raise ValueError("expected paired finite scores or a shared missing outcome")
            total_before += b
            total_after += a
            if b and not a:
                losses.append(row["key"])
            if a and not b:
                gains.append(row["key"])
            if old is not None:
                shifts.append(abs(new - old))
        pairs[f"{before}_to_{after}"] = {
            "denominator": len(rows), "scored": len(shifts),
            "before_somatic": total_before, "after_somatic": total_after,
            "gain_keys": sorted(gains), "loss_keys": sorted(losses),
            "max_abs_margin_delta": max(shifts, default=None),
        }
    return pairs
