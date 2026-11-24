"""Choose a fixed score-blind quota of cohort controls per support cell."""

from collections import defaultdict
from hashlib import sha256
import json


def choose_controls(rows, seed, limit):
    """Return at most limit unmodified rows per tumor support cell."""
    if type(limit) is not int or limit < 0:
        raise ValueError("limit must be a nonnegative integer")
    groups = defaultdict(list)
    seen = set()
    for row in rows:
        identity = row["sample_id"], tuple(row["key"])
        if identity in seen:
            raise ValueError("duplicate sample and allele")
        seen.add(identity)
        payload = json.dumps([seed, identity[0], *identity[1]]).encode()
        groups[tuple(row["tumor_cell"])].append((sha256(payload).digest(), identity, row))
    return [row for cell in sorted(groups) for _, _, row in sorted(groups[cell])[:limit]]
