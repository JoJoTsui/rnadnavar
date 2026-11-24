"""Aggregate exact-allele evidence without treating overlapping mates as independent."""

import math


def count_template_support(templates):
    """Count each template once without returning read identifiers."""
    counts = {"REF": 0, "ALT": 0, "OTHER": 0, "MIXED": 0}
    for alleles in templates.values():
        observed = set(alleles)
        if not observed or observed - {"REF", "ALT", "OTHER"}:
            raise ValueError("invalid template observations")
        state = next(iter(observed)) if len(observed) == 1 else "MIXED"
        counts[state] += 1
    return counts


def zero_alt_upper_bound(ref_templates: int, alpha: float = 0.05) -> float | None:
    """Return the stable zero-ALT upper bound for a reference-template count."""
    if isinstance(ref_templates, bool) or not isinstance(ref_templates, int):
        raise TypeError("ref_templates must be an integer")
    if ref_templates < 0:
        raise ValueError("ref_templates must be nonnegative")

    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise TypeError("alpha must be a real number")
    alpha = float(alpha)
    if not math.isfinite(alpha) or not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be finite and strictly between 0 and 1")

    if ref_templates == 0:
        return None

    return -math.expm1(math.log(alpha) / ref_templates)
