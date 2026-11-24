"""Freeze distinct donor normals for a selected WES recurrence check."""

from collections import defaultdict


def select_current_normals(rows, excluded_donors):
    """Choose one lexically first current-index normal per eligible donor."""
    groups = defaultdict(list)
    aliases = set()
    for row in rows:
        sample, donor = row["sample_id"], row["donor_id"]
        if sample in aliases:
            raise ValueError("duplicate normal sample alias")
        aliases.add(sample)
        if donor not in excluded_donors and row["older_index"] is False:
            groups[donor].append(row)
    return [min(group, key=lambda r: r["sample_id"]) for _, group in sorted(groups.items())]
