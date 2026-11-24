import importlib.util
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")

path = Path(__file__).parents[1] / "bin" / "wes_weak_reference_ablation.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_weak_fit_updates_only_a_copied_classifier_layer():
    layer = torch.nn.Linear(2, 3).requires_grad_(False)
    with torch.no_grad():
        layer.weight.zero_()
        layer.bias.zero_()
    features = torch.tensor([[1., 0.], [0., 2.]])
    trial, receipt = module.fit_final_layer(layer, features)
    assert receipt["updates"] == 10 and receipt["fit_rows"] == 2
    assert 0 < receipt["post_loss"] < receipt["pre_loss"]
    assert receipt["parameter_delta_l2"] > 0
    assert layer.weight.count_nonzero() == layer.bias.count_nonzero() == 0
    assert layer.weight.grad is None and features.grad is None
    assert trial(features).argmax(1).tolist() == [0, 0]


@pytest.mark.parametrize("features", [
    torch.empty(0, 2), torch.ones(2, 4), torch.tensor([[float("nan"), 0.]]),
    torch.ones(2, 2, requires_grad=True),
])
def test_invalid_fit_features_are_rejected(features):
    with pytest.raises(ValueError):
        module.fit_final_layer(torch.nn.Linear(2, 3), features)
