from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_first_supported_draw import first_supported_draw


def arm(draw_depth, tumor_depth, normal_depth=44, **extra):
    return {"draw_depth": draw_depth, "support": {
        "tumor_depth": tumor_depth, "tumor_alt": 2, "normal_depth": normal_depth,
        "normal_alt": 0, "normal_present": True,
    }, **extra}


def test_first_match_uses_realized_depth_and_ignores_scores():
    draws = [arm(24, 28, score=99), arm(32, 30, score=-99), arm(40, 39, score=100)]
    assert first_supported_draw(draws, "40_plus") is draws[1]
    assert first_supported_draw(draws, "20_39") is None
    assert first_supported_draw([{"draw_depth": 24, "support": None}], "40_plus") is None


@pytest.mark.parametrize("depths", [(32,), (24, 24), (24, 32, 40, 48), (24.0,)])
def test_malformed_depth_ladders_rejected_even_after_an_eligible_arm(depths):
    with pytest.raises(ValueError, match="expected a prefix"):
        first_supported_draw([arm(depth, 35) for depth in depths], "40_plus")
