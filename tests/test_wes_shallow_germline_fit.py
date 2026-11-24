import importlib.util
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")

path = Path(__file__).parents[1] / "bin" / "wes_shallow_germline_fit.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_anchored_fit_updates_only_the_copy_and_supports_independent_anchor_count():
    layer = torch.nn.Linear(2, 3).requires_grad_(False)
    with torch.no_grad():
        layer.weight.zero_()
        layer.bias.zero_()
    fit = torch.tensor([[1., 0.], [0., 1.]])
    anchors = torch.tensor([[0., 1.], [1., 0.], [1., 1.]])
    trial, receipts = module.fit_anchored_layer(layer, fit, torch.tensor([0.5, 0.5]), anchors)
    assert receipts["updates"] == 20
    assert receipts["after"]["combined"] < receipts["before"]["combined"]
    assert trial(fit).argmax(1).tolist() == [1, 1]
    assert layer.weight.count_nonzero() == layer.bias.count_nonzero() == 0
    assert layer.weight.grad is None


def test_repeated_view_weighting_matches_one_locus_weight():
    layer = torch.nn.Linear(2, 3)
    sample = torch.tensor([[0., 1.], [1., 0.]])
    simple, _ = module.fit_anchored_layer(layer, sample, torch.ones(2), sample)
    copies, _ = module.fit_anchored_layer(layer, sample[[0, 0, 1]], torch.tensor([0.5, 0.5, 1.]), sample)
    torch.testing.assert_close(simple.weight, copies.weight)
    torch.testing.assert_close(simple.bias, copies.bias)


@pytest.mark.parametrize("weights", [[0., 0.], [float("nan"), 1.], [-0.5, 1.]])
def test_nonfinite_or_invalid_locus_weights_are_rejected(weights):
    sample = torch.ones((2, 2))
    with pytest.raises(ValueError):
        module.fit_anchored_layer(torch.nn.Linear(2, 3), sample, torch.tensor(weights), sample)
