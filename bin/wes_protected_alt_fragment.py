"""Select a protected stress subset using only already observed fragments."""

from hashlib import sha256
import json


def keep_with_one_alt(focal_keys, alt_keys, budget, seed):
    """Retain one observed ALT fragment and fill the remaining focal budget."""
    focal, alt = set(focal_keys), set(alt_keys)
    if type(budget) is not int or budget < 1 or not alt or not alt <= focal:
        raise ValueError("positive budget and a nonempty subset of observed ALT fragments required")

    def rank(key):
        return sha256(json.dumps([seed, *key], separators=(",", ":")).encode()).digest(), key

    anchor = min(alt, key=rank)
    return {anchor, *sorted(focal - {anchor}, key=rank)[:budget - 1]}
