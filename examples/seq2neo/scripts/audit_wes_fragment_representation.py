"""Select one observation from a concordant overlapping read pair."""

from typing import Sequence


def redundant_read_index(
    observations: Sequence[tuple[int, int, str, int, int]],
) -> int | None:
    """Return the redundant record index for an eligible reciprocal pair."""
    if len(observations) != 2:
        return None

    record1, mate1, base1, bq1, mq1 = observations[0]
    record2, mate2, base2, bq2, mq2 = observations[1]

    if record1 == record2:
        return None
    if {mate1, mate2} != {1, 2}:
        return None
    if base1 not in ("A", "C", "G", "T") or base2 != base1:
        return None
    if bq1 < 20 or bq2 < 20 or mq1 < 20 or mq2 < 20:
        return None

    if (bq1, mq1, mate1 == 1) >= (bq2, mq2, mate2 == 1):
        return record2
    return record1
