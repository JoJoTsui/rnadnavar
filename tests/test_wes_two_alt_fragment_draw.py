import importlib.util
from pathlib import Path

import pytest

path = Path(__file__).parents[1] / "bin" / "wes_two_alt_fragment_draw.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_retain_two_distinct_alt_fragments_with_two_or_three_reads():
    alt = {("r", "a"): 1, ("r", "b"): 2, ("r", "c"): 3}
    focal = list(alt) + [("r", str(i)) for i in range(12)]
    anchors, keep = module.alt_fragment_draw(focal, alt, 129221)
    assert anchors == {("r", "a"), ("r", "b")}
    assert sum(alt[key] for key in anchors) == 3
    assert len(keep) == 10 and keep & alt.keys() == anchors
    assert module.alt_fragment_draw(reversed(focal), dict(reversed(list(alt.items()))), 129221) == (anchors, keep)


def test_cannot_use_overlapping_pairs_if_two_anchors_exceed_read_budget():
    alt = {("r", "a"): 2, ("r", "b"): 2}
    assert module.alt_fragment_draw(alt, alt, 1, budget=2) is None
    assert module.alt_fragment_draw(alt, alt, 1, budget=3) is None


def test_missing_allele_or_invalid_budget_raises():
    with pytest.raises(ValueError):
        module.alt_fragment_draw([], {("r", "a"): 1}, 1)
    with pytest.raises(ValueError):
        module.alt_fragment_draw([], {}, 1, budget=True)
