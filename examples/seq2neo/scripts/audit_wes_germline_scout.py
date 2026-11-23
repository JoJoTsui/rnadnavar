"""Nominate germline-like WES omissions without assigning training labels."""

from collections import Counter
from math import isfinite


def summarize_templates(templates, ref, alt):
    """Count exact clean REF, ALT, and ambiguous template observations."""
    counts = Counter()
    orientations = set()
    for observations in templates.values():
        bases = {obs[0] for obs in observations}
        if bases == {ref}:
            counts["ref"] += 1
        elif bases == {alt}:
            counts["alt"] += 1
            orientations.update(obs[2] for obs in observations)
        else:
            counts["ambiguous"] += 1
    return {"depth": len(templates), "ref": counts["ref"], "alt": counts["alt"],
            "ambiguous": counts["ambiguous"], "alt_orientations": len(orientations)}


def nomination(normal, tumor, population_af):
    """Return the first failed nomination gate or the supported evidence state."""
    depth = normal["depth"]
    if depth < 20:
        return "normal_shallow"
    if (min(normal["alt"], normal["ref"]) < 8
            or not 3 * depth <= 10 * normal["alt"] <= 7 * depth
            or 10 * normal["ambiguous"] > depth
            or normal["alt_orientations"] != 2):
        return "normal_not_balanced"
    if population_af is None or not isfinite(population_af) or not 0 < population_af <= 1:
        return "no_positive_population_af"
    if tumor["alt"] < 2:
        return "insufficient_clean_tumor_alt"
    return "supported_germline_nomination"
