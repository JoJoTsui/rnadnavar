import importlib.util
from pathlib import Path

import pytest


path = Path(__file__).parents[1] / "bin" / "thin_wes_normal_fragments.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_nested_fraction_selection_is_order_independent_and_keeps_group_identity():
    keys = [(group, str(index)) for group in ("rg1", "rg2") for index in range(12)]
    half = module.nested_draw(keys, 104729, 1, 2)
    quarter = module.nested_draw(reversed(keys), 104729, 1, 4)
    eighth = module.nested_draw([*keys, *keys], 104729, 1, 8)
    assert eighth < quarter < half
    assert (len(half), len(quarter), len(eighth)) == (12, 6, 3)
    assert module.nested_draw(keys, 104729, 1, 1) == set(keys)
    assert module.nested_draw(keys, 104729, 0, 1) == set()
    assert module.nested_draw(keys, 2750159, 1, 2) != half


@pytest.mark.parametrize(("n", "d"), [(-1, 2), (3, 2), (1, 0), (True, 2)])
def test_invalid_fraction_is_rejected(n, d):
    with pytest.raises(ValueError, match="fraction"):
        module.nested_draw([("rg", "read")], 100, n, d)
