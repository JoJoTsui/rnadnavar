"""Assign complete donors to the new-exposure fit and holdout subsets."""

from fractions import Fraction


def split_donors(pair_counts, holdout_count):
    if len(pair_counts) < 2 or not 1 <= holdout_count < len(pair_counts):
        raise ValueError("Invalid donor count or holdout_count")

    caps = {"fit": len(pair_counts) - holdout_count, "holdout": holdout_count}
    totals = {"fit": 0, "holdout": 0}
    counts = {"fit": 0, "holdout": 0}
    result = {}

    for donor in sorted(pair_counts, key=lambda d: (-pair_counts[d], d)):
        candidates = [
            partition
            for partition in ("fit", "holdout")
            if counts[partition] < caps[partition]
        ]
        partition = min(
            candidates,
            key=lambda p: (
                Fraction(totals[p], caps[p]),
                p != "fit",
            ),
        )
        result[donor] = partition
        totals[partition] += pair_counts[donor]
        counts[partition] += 1

    return result
