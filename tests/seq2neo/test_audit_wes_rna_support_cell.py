from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_rna_support_cell import depth_cell


@pytest.mark.parametrize(
    "depths, bands",
    [
        ((29, 39, 19, 9), ("20_29", "20_39", "below_20", "1_9")),
        ((30, 40, 20, 10), ("30_39", "40_plus", "20_39", "10_29")),
        ((39, 40, 39, 29), ("30_39", "40_plus", "20_39", "10_29")),
        ((40, 40, 40, 30), ("40_plus", "40_plus", "40_plus", "30_plus")),
        ((19, 20, 1, 1), None),
        ((20, 19, 1, 1), None),
        ((20, 20, 0, 1), None),
        ((20, 20, 1, 0), None),
    ],
)
def test_support_cells_keep_coverage_boundaries_explicit(depths, bands):
    inputs = dict(zip(("model_td", "model_nd", "native_td", "rna_dp"), depths))
    cell = depth_cell(dict(inputs, sample_id="test", substitution="C>G"))
    assert cell == (("test", "C>G", *bands) if bands else None)
