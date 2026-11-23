HALVES = ("A", "B")
LIBRARIES = ("LL", "IL")


def _other_half(half):
    return "B" if half == "A" else "A"


def _other_library(library):
    return "IL" if library == "LL" else "LL"


def arm_pairs():
    """Return the eight same-library and cross-library role-fixed arms."""
    arms = []
    for tumor_library in LIBRARIES:
        for tumor_half in HALVES:
            normal_half = _other_half(tumor_half)
            arms.append((
                tumor_library,
                tumor_half,
                tumor_library,
                normal_half,
            ))
            arms.append((
                tumor_library,
                tumor_half,
                _other_library(tumor_library),
                normal_half,
            ))
    return tuple(arms)


def _row_values(row):
    if not isinstance(row, dict):
        raise ValueError("each target row must be a mapping")
    if "somatic" not in row or "support_match" not in row:
        raise ValueError("each target row must contain somatic and support_match")
    somatic = row["somatic"]
    support_match = row["support_match"]
    if not isinstance(somatic, bool) or not isinstance(support_match, bool):
        raise ValueError("somatic and support_match must be boolean")
    return somatic, support_match


def _empty_table():
    return {
        "neither": 0,
        "same_only": 0,
        "cross_only": 0,
        "both": 0,
    }


def _update_table(table, same_somatic, cross_somatic):
    if same_somatic and cross_somatic:
        table["both"] += 1
    elif same_somatic:
        table["same_only"] += 1
    elif cross_somatic:
        table["cross_only"] += 1
    else:
        table["neither"] += 1


def paired_counts(arms):
    """Return paired same-versus-cross somatic contingency counts."""
    expected = arm_pairs()
    if set(arms) != set(expected) or len(arms) != len(expected):
        raise ValueError("expected exactly the eight experiment arms")

    target_keys = None
    for arm in expected:
        rows = arms[arm]
        if not isinstance(rows, dict) or not rows:
            raise ValueError("each arm must contain a nonempty target mapping")
        keys = set(rows)
        if target_keys is None:
            target_keys = keys
        elif keys != target_keys:
            raise ValueError("all arms must have identical nonempty target keys")

    result = {}
    for tumor_library in LIBRARIES:
        for tumor_half in HALVES:
            normal_half = _other_half(tumor_half)
            same_arm = (
                tumor_library,
                tumor_half,
                tumor_library,
                normal_half,
            )
            cross_arm = (
                tumor_library,
                tumor_half,
                _other_library(tumor_library),
                normal_half,
            )
            same_rows = arms[same_arm]
            cross_rows = arms[cross_arm]

            all_keys = _empty_table()
            common_support = _empty_table()
            for key in target_keys:
                same_somatic, same_support = _row_values(same_rows[key])
                cross_somatic, cross_support = _row_values(cross_rows[key])
                _update_table(all_keys, same_somatic, cross_somatic)
                if same_support and cross_support:
                    _update_table(common_support, same_somatic, cross_somatic)

            result[f"{tumor_library}_{tumor_half}"] = {
                "all_keys": all_keys,
                "common_support": common_support,
            }

    return result
