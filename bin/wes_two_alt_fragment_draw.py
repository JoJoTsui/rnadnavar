"""Choose two observed ALT-bearing fragments for a fixed-budget stress view."""

from hashlib import sha256
from itertools import combinations
import json


def alt_fragment_draw(focal_keys, alt_counts, seed, budget=10):
    focal = set(focal_keys)
    if type(budget) is not int or budget < 2 or not alt_counts.keys() <= focal:
        raise ValueError("budget and ALT fragment identities must match the focal frame")
    if any(type(n) is not int or n <= 0 for n in alt_counts.values()):
        raise ValueError("ALT counts must be positive integer alignment counts")
    if len(focal - alt_counts.keys()) < budget - 2:
        return None

    def rank(key):
        return sha256(json.dumps([seed, *key]).encode()).digest(), key

    ordered = sorted((key for key, n in alt_counts.items() if n <= 2), key=rank)
    for a, b in combinations(ordered, 2):
        if alt_counts[a] + alt_counts[b] <= 3:
            anchors = {a, b}
            filler = sorted(focal - alt_counts.keys(), key=rank)[:budget - 2]
            return anchors, anchors | set(filler)
    return None
