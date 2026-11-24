"""Score-blind, nested sampling of whole normal DNA fragments."""

from hashlib import sha256
import json


def nested_draw(keys, seed, numerator, denominator):
    """Return an exact floor-fraction of the distinct fragment identities."""
    if (type(numerator) is not int or type(denominator) is not int
            or denominator <= 0 or not 0 <= numerator <= denominator):
        raise ValueError("expected an integer fraction from zero to one")
    values = set(keys)

    def ordering(key):
        digest = sha256(json.dumps([seed, *key], separators=(",", ":")).encode()).digest()
        return digest, key

    ranked = sorted(values, key=ordering)
    return set(ranked[:len(values) * numerator // denominator])
