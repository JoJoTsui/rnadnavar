"""Build an exact-depth pair using whole-template observation groups."""

from materialize_wes_recall_stress import digest


def paired_template_groups(
    alt_templates,
    ref_templates,
    fixed_depth,
    case_id,
    seed,
    target_depth=35,
):
    if (
        isinstance(fixed_depth, bool)
        or not isinstance(fixed_depth, int)
        or fixed_depth < 0
    ):
        raise ValueError("fixed_depth must be a non-negative integer")
    if (
        isinstance(target_depth, bool)
        or not isinstance(target_depth, int)
        or target_depth < 0
    ):
        raise ValueError("target_depth must be a non-negative integer")

    try:
        alt_groups = set(alt_templates)
        ref_groups = set(ref_templates)
    except TypeError as exc:
        raise ValueError("template groups must be hashable") from exc

    if alt_groups & ref_groups:
        raise ValueError("ALT and REF template groups must be disjoint")

    alt_count = len(alt_groups)
    if alt_count < 3 or alt_count > 6:
        return None

    common_ref_count = target_depth - fixed_depth - alt_count
    if common_ref_count < 0:
        return None

    replacement_count = alt_count - 2
    if len(ref_groups) < common_ref_count + replacement_count:
        return None

    def rank(groups, role):
        return sorted(
            groups,
            key=lambda identity: (
                digest((seed, case_id, role, identity)),
                repr(identity),
            ),
        )

    ranked_alt = rank(alt_groups, "ALT")
    ranked_ref = rank(ref_groups, "REF")

    common_refs = frozenset(ranked_ref[:common_ref_count])
    replacement_refs = frozenset(
        ranked_ref[common_ref_count : common_ref_count + replacement_count]
    )

    depth_only = frozenset(ranked_alt) | common_refs
    depth_and_alt = frozenset(ranked_alt[:2]) | common_refs | replacement_refs

    return {
        "depth_only": depth_only,
        "depth_and_alt": depth_and_alt,
    }
