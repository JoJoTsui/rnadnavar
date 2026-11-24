"""Select observed fragments with an exact accepted-alignment count."""

from hashlib import sha256
import json


def exact_fragment_filler(weights, total, seed):
    """Return deterministic fragment identities, or None if the sum is impossible."""
    if type(total) is not int or total < 0:
        raise ValueError("total must be a nonnegative integer")
    if any(type(n) is not int or n <= 0 for n in weights.values()):
        raise ValueError("fragment counts must be positive integers")

    def rank(key):
        return sha256(json.dumps([seed, *key]).encode()).digest(), key

    choices = {0: ()}
    for key in sorted(weights, key=rank):
        for subtotal, selected in tuple(choices.items()):
            next_total = subtotal + weights[key]
            if next_total <= total and next_total not in choices:
                choices[next_total] = (*selected, key)
        if total in choices:
            return choices[total]
    return choices.get(total)
