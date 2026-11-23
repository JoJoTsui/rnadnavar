"""Select a prespecified prepared-input draw before model scoring."""

from audit_wes_support_overlap import NORMAL_BANDS, support_stratum


DEPTHS = (24, 32, 40)


def first_supported_draw(draws, normal_band):
    """Return the first exact-support arm in the verified attempted depth prefix."""
    if normal_band not in NORMAL_BANDS:
        raise ValueError(f"unknown normal band: {normal_band!r}")
    attempts = list(draws)
    observed_depths = tuple(row["draw_depth"] for row in attempts)
    if any(type(depth) is not int for depth in observed_depths) or observed_depths != DEPTHS[:len(attempts)]:
        raise ValueError(f"expected a prefix of {DEPTHS} for draw attempts")
    for row in attempts:
        support = row["support"]
        if support is not None and support_stratum(support) == ("30_39", normal_band):
            return row
    return None
