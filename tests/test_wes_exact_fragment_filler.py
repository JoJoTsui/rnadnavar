import importlib.util
from pathlib import Path

import pytest

path = Path(__file__).parents[1] / "bin" / "wes_exact_fragment_filler.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_exact_fill_uses_unique_observed_fragments_and_is_deterministic():
    weights = {("rg", "a"): 1, ("rg", "b"): 2, ("alt-rg", "c"): 2, ("rg", "d"): 4}
    result = module.exact_fragment_filler(weights, 6, 129221)
    assert len(set(result)) == len(result)
    assert sum(weights[k] for k in result) == 6
    assert result == module.exact_fragment_filler(dict(reversed(list(weights.items()))), 6, 129221)


def test_unreachable_target_and_invalid_counts():
    weights = {("rg", "paired"): 2}
    assert module.exact_fragment_filler(weights, 0, 1) == ()
    assert module.exact_fragment_filler(weights, 1, 1) is None
    with pytest.raises(ValueError):
        module.exact_fragment_filler({("rg", "bad"): 0}, 4, 1)
