"""Whole-template witnesses for a fixed-depth paired audit."""


def disjoint_depth_pools(weighted_templates, common_depth, replacement_depth):
    if (
        not isinstance(common_depth, int)
        or isinstance(common_depth, bool)
        or not isinstance(replacement_depth, int)
        or isinstance(replacement_depth, bool)
        or common_depth < 0
        or replacement_depth < 0
    ):
        raise ValueError("invalid depth target")

    seen_ids = set()
    entries = []
    for entry in weighted_templates:
        try:
            template_id, depth = entry
        except (TypeError, ValueError):
            raise ValueError("invalid weighted template")

        if template_id in seen_ids:
            raise ValueError("duplicate template ID")
        seen_ids.add(template_id)

        if (
            not isinstance(depth, int)
            or isinstance(depth, bool)
            or depth <= 0
        ):
            raise ValueError("invalid encoded depth")

        entries.append((template_id, depth))

    dp = {(0, 0): (frozenset(), frozenset())}

    for template_id, depth in entries:
        previous = list(dp.items())
        for (common_sum, replacement_sum), witnesses in previous:
            common, replacement = witnesses

            if common_sum + depth <= common_depth:
                key = (common_sum + depth, replacement_sum)
                dp.setdefault(
                    key,
                    (common | {template_id}, replacement),
                )

            if replacement_sum + depth <= replacement_depth:
                key = (common_sum, replacement_sum + depth)
                dp.setdefault(
                    key,
                    (common, replacement | {template_id}),
                )

    result = dp.get((common_depth, replacement_depth))
    if result is None:
        return None
    return frozenset(result[0]), frozenset(result[1])
