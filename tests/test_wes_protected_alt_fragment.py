import importlib.util
from pathlib import Path

import pytest


path = Path(__file__).parents[1] / "bin" / "wes_protected_alt_fragment.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_observed_alt_is_retained_in_nested_reproducible_budgets():
    focal = [(group, str(index)) for group in ("rg1", "rg2") for index in range(12)]
    alt = {("rg1", "1"), ("rg2", "1")}
    small = module.keep_with_one_alt(focal, alt, 8, 104729)
    larger = module.keep_with_one_alt(reversed(focal), alt, 16, 104729)
    assert len(small) == 8
    assert len(larger) == 16
    assert small < larger < set(focal)
    assert small & alt
    assert small == module.keep_with_one_alt([*reversed(focal), *focal], alt, 8, 104729)
    assert module.keep_with_one_alt(focal, alt, 50, 104729) == set(focal)


@pytest.mark.parametrize(
    ("alt", "budget"),
    [(set(), 1), ({("other", "1")}, 1), ({("rg1", "1")}, 0), ({("rg1", "1")}, True)],
)
def test_invalid_alt_sources_or_budgets_are_rejected(alt, budget):
    with pytest.raises(ValueError):
        module.keep_with_one_alt([("rg1", "1")], alt, budget, 104729)
