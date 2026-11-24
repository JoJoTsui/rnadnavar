"""Derive a technical grouping target from usable focal ALT observations."""

from collections.abc import Hashable, Mapping, Sequence

from audit_wes_approved_hard_fragments import concordant_alt_pair_count


def fragment_target(
    templates: Mapping[Hashable, Sequence[tuple[str, int, bool, bool, bool]]],
    alt: str,
) -> int | None:
    """Return one for a concordant pair and zero for two pure ALT templates."""
    supporting = [views for views in templates.values() if any(row[0] == alt for row in views)]
    if any(row[0] != alt for views in supporting for row in views):
        return None
    if sum(map(len, supporting)) != 2:
        return None
    if len(supporting) == 2:
        return 0
    return 1 if concordant_alt_pair_count(templates, alt) == 1 else None
