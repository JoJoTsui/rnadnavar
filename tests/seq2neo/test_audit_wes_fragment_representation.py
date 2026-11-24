from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_fragment_representation import redundant_read_index


@pytest.mark.parametrize("right, expected", [
    ((2, 2, "C", 24, 35), 2),
    ((2, 2, "C", 25, 36), 1),
    ((2, 2, "C", 25, 35), 2),
    ((2, 2, "A", 25, 35), None),
    ((2, 2, "C", 19, 35), None),
    ((2, 2, "C", 25, 19), None),
    ((2, 1, "C", 25, 35), None),
    ((1, 2, "C", 25, 35), None),
])
def test_only_concordant_high_quality_opposite_mates_collapse(right, expected):
    left = (1, 1, "C", 25, 35)
    assert redundant_read_index([left, right]) == expected
    assert redundant_read_index([right, left]) == expected


@pytest.mark.parametrize("base", ["", "N", "AC"])
def test_ambiguous_bases_and_singletons_stay_untouched(base):
    left, right = (1, 1, base, 30, 30), (2, 2, base, 30, 30)
    assert redundant_read_index([left, right]) is None
    assert redundant_read_index([left]) is None
