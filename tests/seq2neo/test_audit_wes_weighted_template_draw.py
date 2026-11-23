from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_weighted_template_draw import disjoint_depth_pools


def test_weighted_pools_are_deterministic_exact_and_disjoint():
    rows = [("pair-a", 2), ("single-a", 1), ("pair-b", 2), ("single-b", 1)]
    common, replacement = disjoint_depth_pools(iter(rows), 3, 2)
    assert (common, replacement) == (frozenset({"pair-a", "single-a"}), frozenset({"pair-b"}))


def test_same_template_cannot_fill_both_pools():
    assert disjoint_depth_pools([("pair", 2)], 2, 2) is None


def test_exact_sum_requires_an_attainable_composition():
    assert disjoint_depth_pools([("pair-a", 2), ("pair-b", 2)], 1, 2) is None
    assert disjoint_depth_pools([], 0, 0) == (frozenset(), frozenset())


@pytest.mark.parametrize(
    "rows,common,replacement",
    [
        ([("pair", 2), ("pair", 2)], 2, 2),
        ([("single", True)], 1, 0),
        ([("single", 0)], 1, 0),
        ([], True, 0),
        ([], 0, -1),
    ],
)
def test_invalid_weighted_draw_inputs(rows, common, replacement):
    with pytest.raises(ValueError):
        disjoint_depth_pools(rows, common, replacement)
