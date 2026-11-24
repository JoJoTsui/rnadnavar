"""Match historical weak classes by donor and realized native support."""

from collections import defaultdict
from hashlib import sha256
import json


def exact_support_pairs(rows, seed):
    """Return Germline/Somatic pairs and unused rows without consulting scores."""
    groups = defaultdict(lambda: {1: [], 2: []})
    seen = set()
    for row in rows:
        key = row["sample_id"], tuple(row["key"])
        if key in seen:
            raise ValueError("duplicate sample and allele")
        seen.add(key)
        code = row["class_code"]
        if type(code) is not int or code not in (1, 2):
            raise ValueError("expected historical Germline (1) or Somatic (2)")
        td, _, ta, _ = row["precap"][0]
        nd, _, na, _ = row["precap"][1]
        group = row["donor_id"], td, ta, nd, na
        rank = sha256(json.dumps([seed, key[0], *key[1]]).encode()).digest()
        groups[group][code].append((rank, key, row))
    pairs = []
    unused = []
    for key in sorted(groups):
        germ, somatic = (sorted(groups[key][code]) for code in (1, 2))
        count = min(len(germ), len(somatic))
        pairs.extend((x[2], y[2]) for x, y in zip(germ[:count], somatic[:count], strict=True))
        unused.extend(row for _, _, row in germ[count:] + somatic[count:])
    return pairs, unused
