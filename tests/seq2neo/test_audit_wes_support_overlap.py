from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_support_overlap import overlap_counts, support_stratum


def test_support_requires_both_depth_bands_and_observed_normal():
    row = {"tumor_depth": 29, "tumor_alt": 2, "normal_depth": 39, "normal_alt": 0, "normal_present": True}
    assert support_stratum(row) == ("20_29", "20_39")
    assert support_stratum({**row, "tumor_depth": 30, "normal_depth": 40}) == ("30_39", "40_plus")
    for field, value in (("normal_present", False), ("normal_present", "false"), ("normal_alt", 1), ("tumor_alt", 3),
                         ("tumor_depth", 40), ("normal_depth", 19)):
        assert support_stratum({**row, field: value}) is None


def test_overlap_stays_within_each_stratum_and_reports_empty_cells():
    left = {("20_29", "20_39"): 9, ("30_39", "40_plus"): 2}
    right = {("20_29", "20_39"): 2, ("20_29", "40_plus"): 10, ("30_39", "40_plus"): 5}
    found = overlap_counts(left, right)
    assert [r["possible_pairs"] for r in found] == [2, 0, 0, 2]
    assert found[2]["left"] == found[2]["right"] == 0


@pytest.mark.parametrize("bad", [{("20_29", "20_39"): -1}, {("20_29", "20_39"): True},
                                 {("30_39", "below"): 1}])
def test_invalid_support_counts_fail_closed(bad):
    with pytest.raises(ValueError):
        overlap_counts(bad, {})
