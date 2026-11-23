from audit_wes_hard_control_matches import (
    NORMAL_BANDS,
    TUMOR_BANDS,
    ineligibility,
    normal_band,
    tumor_band,
)


def support_stratum(row):
    """Return the supported stratum for a row, or None when unsupported."""
    if not row.get("normal_present", False):
        return None

    if ineligibility(row):
        return None

    tumor = tumor_band(row["tumor_depth"])
    normal = normal_band(row["normal_depth"])
    if tumor is None or normal is None:
        return None

    return (tumor, normal)


def overlap_counts(left, right):
    """Return mechanical match opportunities for every supported stratum."""
    expected = {
        (tumor, normal)
        for tumor in TUMOR_BANDS
        for normal in NORMAL_BANDS
    }

    for name, counts in (("left", left), ("right", right)):
        if not hasattr(counts, "items"):
            raise TypeError(f"{name} must be a mapping")

        for stratum, count in counts.items():
            if stratum not in expected:
                raise ValueError(f"unknown support stratum: {stratum!r}")
            if type(count) is not int or count < 0:
                raise ValueError(
                    f"{name} count for {stratum!r} must be a nonnegative integer"
                )

    return [
        {
            "tumor_depth_band": tumor,
            "normal_depth_band": normal,
            "left": left.get((tumor, normal), 0),
            "right": right.get((tumor, normal), 0),
            "possible_pairs": min(
                left.get((tumor, normal), 0),
                right.get((tumor, normal), 0),
            ),
        }
        for tumor in TUMOR_BANDS
        for normal in NORMAL_BANDS
    ]
