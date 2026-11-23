import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_exposure_recall import checkpoint_decisions, paired_transitions


def evidence(position, logits):
    calls, margins = checkpoint_decisions(logits)
    return {"key": ["chr1", position, "A", "C"], "calls": calls, "somatic_margin": margins}


def test_equal_totals_preserve_opposing_allele_changes():
    positive, negative = [0, 0, 1], [1, 0, 0]
    rows = [
        evidence(1, {"frozen": positive, "control": positive, "treatment": negative}),
        evidence(2, {"frozen": negative, "control": negative, "treatment": positive}),
        evidence(3, None),
    ]
    t = paired_transitions(rows)["control_to_treatment"]
    assert t["before_somatic"] == t["after_somatic"] == 1
    assert t["gain_keys"] == [["chr1", 2, "A", "C"]]
    assert t["loss_keys"] == [["chr1", 1, "A", "C"]]
    assert t["denominator"] == 3 and t["scored"] == 2
    assert t["max_abs_margin_delta"] == 2


def test_shared_missing_row_retained_without_margin():
    t = paired_transitions([evidence(1, None)])["frozen_to_control"]
    assert t["denominator"] == 1 and t["scored"] == 0
    assert t["max_abs_margin_delta"] is None


@pytest.mark.parametrize("values", (None, [0, 0], [0, 0, float("inf")], [0, 0, True]))
def test_incomplete_or_nonfinite_logits_rejected(values):
    with pytest.raises(ValueError, match="invalid class logits"):
        checkpoint_decisions(dict.fromkeys(("frozen", "control", "treatment"), values))


def test_missing_checkpoint_and_nonpaired_scores_refused():
    with pytest.raises(ValueError, match="expected frozen"):
        checkpoint_decisions({"frozen": [0, 0, 1]})
    with pytest.raises(ValueError, match="expected frozen"):
        checkpoint_decisions(["frozen", "control", "treatment"])
    row = evidence(1, None)
    row["somatic_margin"]["control"] = 0.2
    with pytest.raises(ValueError, match="paired finite"):
        paired_transitions([row])
