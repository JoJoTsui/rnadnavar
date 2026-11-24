"""Describe native shallow-normal support in comparable bands."""

from numbers import Integral


def support_cell(depth, normal_alt, tumor_depth, tumor_alt):
    """Return (depth_band, normal_alt_band, tumor_depth_band, tumor_alt_band)."""
    for name, value in (
        ("depth", depth),
        ("normal_alt", normal_alt),
        ("tumor_depth", tumor_depth),
        ("tumor_alt", tumor_alt),
    ):
        if isinstance(value, bool) or not isinstance(value, Integral) or value < 0:
            raise ValueError(f"{name} must be a nonnegative integer")

    if not 1 <= depth <= 19:
        raise ValueError("depth must be between 1 and 19")
    if normal_alt > depth:
        raise ValueError("normal ALT cannot exceed normal depth")
    if tumor_alt < 2:
        raise ValueError("tumor ALT must be at least 2")
    if tumor_depth < tumor_alt:
        raise ValueError("tumor ALT cannot exceed tumor depth")

    return (
        "1-9" if depth <= 9 else "10-19",
        "0" if normal_alt == 0 else "1" if normal_alt == 1 else "2+",
        "1-19" if tumor_depth <= 19 else "20-39" if tumor_depth <= 39 else "40+",
        "2-3" if tumor_alt <= 3 else "4+",
    )
