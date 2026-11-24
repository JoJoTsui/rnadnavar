import importlib.util
from pathlib import Path
import sys

import pytest
import torch


scripts = Path(__file__).parents[1] / "examples" / "seq2neo" / "scripts"
spec = importlib.util.spec_from_file_location("donor_transfer", scripts / "audit_wes_fragment_donor_transfer.py")
audit = importlib.util.module_from_spec(spec)
sys.path.insert(0, str(scripts))
try:
    spec.loader.exec_module(audit)
finally:
    sys.path.pop(0)


def row(donor, target, split="fit"):
    return {
        "sample_id": donor, "key": ["chr2", target + 1, "A", "C"],
        "donor": donor, "split": split, "biological_target": None, "target": target,
        "equal_template_length_opposite_strand": target,
        "baseline_vector": [5 * int(donor) + target], "geometry_vector": [3 * int(donor) + target],
    }


def test_validation_returns_exclusively_fit_donors():
    dataset = {
        "task": "technical_same_fragment_for_two_ALT_observations", "biological_target": None,
        "fit_donors": ["1", "2"], "held_donors": ["3"],
        "observations": {"fit": [row("1", 0), row("2", 1)], "held": [row("3", 0, "held")]},
    }
    assert [r["donor"] for r in audit.validated_fit(dataset)] == ["1", "2"]
    dataset["observations"]["held"][0]["donor"] = "1"
    dataset["held_donors"] = ["1"]
    with pytest.raises(ValueError, match="donor overlap"):
        audit.validated_fit(dataset)


def test_rates_with_a_missing_class_and_invalid_inputs():
    assert audit.binary_metrics((1, 1), [1, 0]) == {
        "TP": 1, "FN": 1, "TN": 0, "FP": 0, "sensitivity": 0.5,
        "specificity": None, "balanced_accuracy": None,
    }
    with pytest.raises(ValueError, match="binary"):
        audit.binary_metrics([0], [2])


def test_fold_standardization_uses_other_donors_and_scores_each_row_once(monkeypatch):
    rows = [row(donor, target) for donor in ("1", "2", "14") for target in (0, 1)]
    seen = []

    def fit(_zero, features, truth):
        seen.append(len(truth))
        assert torch.allclose(features.mean(0), torch.zeros(2, dtype=features.dtype), atol=1e-12)
        return {}

    monkeypatch.setattr(audit, "fit_residual", fit)
    monkeypatch.setattr(audit, "predict_margin", lambda margins, _features, _fit: margins)
    predictions, folds = audit.folded_predictions(rows, 1, 1)
    assert len(predictions) == len({(r["sample_id"], tuple(r["key"])) for r in predictions}) == 6
    assert seen == [4] * 6
    assert all(donor not in fold["training_donors"] for donor, fold in folds.items())
    assert audit.report_metrics(predictions)["donor_macro"]["length_strand_rule"] == {
        "balanced_accuracy": 1, "donor_count": 3,
    }
