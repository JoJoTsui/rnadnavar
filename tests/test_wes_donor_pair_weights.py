import importlib.util
from collections import defaultdict
from pathlib import Path

import pytest

path = Path(__file__).parents[1] / "bin" / "wes_donor_pair_weights.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_donor_and_class_weight_is_equal_with_unequal_pair_counts():
    rows = [
        {"donor_id": donor, "pair_id": pair_id, "weak_target": target}
        for pair_id, donor in enumerate(("a", "a", "a", "b"))
        for target in (2, 1)
    ]
    weights = module.donor_pair_weights(rows)
    totals = defaultdict(float)
    for row, weight in zip(rows, weights, strict=True):
        totals[row["donor_id"], row["weak_target"]] += weight
    assert list(totals.values()) == pytest.approx([0.25] * 4)
    assert sum(weights) == pytest.approx(1.)
    assert list(reversed(weights)) == module.donor_pair_weights(reversed(rows))


def test_pairs_require_two_classes_from_one_donor():
    g = {"donor_id": "a", "pair_id": 0, "weak_target": 1}
    for second in ({**g}, {**g, "donor_id": "b", "weak_target": 2}):
        with pytest.raises(ValueError):
            module.donor_pair_weights([g, second])
    with pytest.raises(ValueError):
        module.donor_pair_weights([])
