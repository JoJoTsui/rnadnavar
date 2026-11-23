from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_native_depth_capacity import native_depth_capacity


def test_native_bands_distinguish_a_measured_subset_of_refs():
    p, r1, r2, raw_ineligible = [("chr2", k, "A", "C") for k in (10, 20, 30, 40)]
    cell = {"positive_keys": [p], "reference_keys": [r1, r2, raw_ineligible]}
    assert [x["possible_blocks"] for x in native_depth_capacity(cell, {p: 20}, {r1: 39, r2: 20})] == [0, 1, 0]
    assert [x["possible_blocks"] for x in native_depth_capacity(cell, {p: 19}, {r1: 39, r2: 20})] == [0, 0, 0]
    assert [x["possible_blocks"] for x in native_depth_capacity(cell, {p: 40}, {r1: 40, r2: 100})] == [0, 0, 1]


@pytest.mark.parametrize("depth", [-1, False, 1.5])
def test_invalid_corrected_depth_rejected(depth):
    p = ("chr2", 4, "A", "C")
    with pytest.raises(ValueError, match="nonnegative integer"):
        native_depth_capacity({"positive_keys": [p], "reference_keys": []}, {p: depth}, {})


def test_unknown_reference_or_duplicate_input_is_rejected():
    p, r = ("chr2", 4, "A", "C"), ("chr2", 8, "A", "C")
    with pytest.raises(ValueError, match="model-support cell"):
        native_depth_capacity({"positive_keys": [p], "reference_keys": []}, {p: 25}, {r: 20})
    with pytest.raises(ValueError, match="duplicate allele"):
        native_depth_capacity({"positive_keys": [p], "reference_keys": [r, r]}, {p: 25}, {})
