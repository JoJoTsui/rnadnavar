"""Evidence and difficulty gates for approved fragment-aware examples."""

from collections.abc import Hashable, Mapping, Sequence
from math import isfinite


def concordant_alt_pair_count(
    templates: Mapping[
        Hashable,
        Sequence[tuple[str, int, bool, bool, bool]],
    ],
    alt: str,
) -> int:
    """Count fragments containing one ALT record for each exact mate flag."""
    count = 0
    for records in templates.values():
        if len(records) != 2:
            continue
        if {record[1] for record in records} != {64, 128}:
            continue
        if all(record[0] == alt for record in records):
            count += 1
    return count


def hard_label_example(class_code: int, somatic_margin: float | None) -> bool:
    """Select a difficult example whose class was already approved."""
    if somatic_margin is None or not isfinite(somatic_margin):
        raise ValueError("somatic_margin must be a finite float")

    if class_code == 0:
        return somatic_margin >= -2.0
    if class_code == 2:
        return abs(somatic_margin) <= 2.0
    raise ValueError(f"unknown class code: {class_code}")
