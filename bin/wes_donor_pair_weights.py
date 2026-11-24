"""Assign equal total fit weight to each donor and class within a donor."""

from collections import Counter, defaultdict


def donor_pair_weights(rows):
    rows = list(rows)
    pairs = defaultdict(list)
    for i, row in enumerate(rows):
        target = row["weak_target"]
        if type(target) is not int or target not in (1, 2):
            raise ValueError("expected integer weak class 1 or 2")
        pairs[row["pair_id"]].append((i, row["donor_id"], target))
    if not pairs:
        raise ValueError("at least one pair is required")
    for members in pairs.values():
        if (len(members) != 2 or members[0][1] != members[1][1]
                or {target for _, _, target in members} != {1, 2}):
            raise ValueError("each pair needs one donor and one row of each weak class")
    counts = Counter(members[0][1] for members in pairs.values())
    weights = [0.] * len(rows)
    for members in pairs.values():
        for i, donor, _ in members:
            weights[i] = 1 / (2 * len(counts) * counts[donor])
    return weights
