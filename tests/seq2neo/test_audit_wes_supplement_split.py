from collections import Counter
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_supplement_split import split_donors


def test_fits_only_to_requested_donor_caps_and_is_order_independent():
    counts = {"large": 4, "other": 4, "third": 3, "a": 1, "b": 1}
    splits = split_donors(counts, 2)
    assert splits == split_donors(dict(reversed(list(counts.items()))), 2)
    assert Counter(splits.values()) == {"fit": 3, "holdout": 2}
    assert splits["large"] == "fit"
    assert splits["other"] == "holdout"


@pytest.mark.parametrize("counts,hold", [({"a": 1},1),({"a":1,"b":1},0),({"a":1,"b":1},2)])
def test_invalid_split_sizes_are_rejected(counts, hold):
    with pytest.raises(ValueError):
        split_donors(counts,hold)
