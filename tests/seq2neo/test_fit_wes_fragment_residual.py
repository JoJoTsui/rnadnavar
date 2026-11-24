from pathlib import Path
import sys

import pytest

torch = pytest.importorskip("torch")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from fit_wes_fragment_residual import fit_residual, predict_margin


def test_zero_weights_preserve_frozen_margins():
    base = torch.tensor([-2.0, 0.0, 1.5], dtype=torch.float64)
    features = torch.ones(3, 2, dtype=torch.float64)
    result = predict_margin(base, features, {"coefficients": [0.0, 0.0], "bias": 0.0})
    torch.testing.assert_close(result, base, rtol=0, atol=0)


def test_fixed_fit_uses_an_informative_feature_without_mutating_evidence():
    base = torch.zeros(4, dtype=torch.float64)
    features = torch.tensor([[-1.0, 0.0], [-1.0, 0.0], [1.0, 0.0], [1.0, 0.0]], dtype=torch.float64)
    labels = torch.tensor([0.0, 0.0, 1.0, 1.0], dtype=torch.float64)
    original = features.clone()
    fitted = fit_residual(base, features, labels)
    assert fitted == fit_residual(base, features, labels)
    assert fitted["coefficients"][0] > 0 and fitted["coefficients"][1] == 0
    assert (predict_margin(base, features, fitted) > 0).tolist() == [False, False, True, True]
    assert not base.any() and torch.equal(original, features)
