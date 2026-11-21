"""Behavior tests for the matched existing-label ablation."""

import importlib
import json
from pathlib import Path

import pytest


@pytest.fixture
def ablation(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
    return importlib.import_module("run_wes_alt2_existing_label_ablation")


def test_paired_metrics_preserve_denominators_and_change_directions(ablation):
    rows = [
        ("first", True, 2), ("second", True, 2), ("third", True, 0),
        ("fourth", True, 1), ("fifth", False, 2),
    ]
    control = [(2, .8), (0, .2), (2, .8), (0, .2), (2, .8)]
    treatment = [(0, .3), (2, .9), (0, .1), (0, .12), (2, .7)]
    result = ablation.paired_metrics(rows, control, treatment)

    assert result["alt2"]["control"] == {"tp": 1, "fp": 1, "fn": 1, "tn": 1}
    assert result["alt2"]["treatment"] == {"tp": 1, "fp": 0, "fn": 1, "tn": 2}
    assert result["alt2"]["paired"] == {
        "tp_gained": ["second"], "tp_lost": ["first"], "fp_gained": [], "fp_lost": ["third"],
    }
    assert result["all"]["treatment"]["tp"] == 2
    assert result["all"]["somatic_score_delta"]["changed"] == 5


def test_paired_metrics_treat_absent_positive_denominator_as_insufficient(ablation):
    result = ablation.paired_metrics([("first", True, 0)], [(2, .8)], [(0, .1)])
    assert result["alt2"]["status"] == "insufficient"
    assert result["alt2"]["missing_denominators"] == ["workflow_somatic"]


def test_penalty_is_zero_off_mask_and_divided_by_full_batch(ablation):
    torch = pytest.importorskip("torch")
    logits = torch.zeros((5, 3), requires_grad=True)
    labels = torch.tensor([0, 0, 1, 2, 0])
    precap = torch.zeros((5, 3, 4))
    precap[:, 0, 2] = torch.tensor([2, 1, 2, 2, 3])
    term = ablation.reference_alt2_ce(logits, {"label": labels, "precap": precap})
    assert term.item() == pytest.approx(torch.log(torch.tensor(3.)).item() / 5)
    term.backward()
    assert logits.grad[0, 0].item() == pytest.approx(-2 / 15)
    assert torch.count_nonzero(logits.grad[1:]).item() == 0


def test_probe_plan_refuses_indices_repeated_between_batches(ablation, tmp_path):
    plan = tmp_path / "probe.json"
    plan.write_text(json.dumps({
        "schema": "wes_alt2_existing_label_probe.v1", "reference": "GRCh38",
        "tree": str(tmp_path), "tree_catalog_sha256": "a" * 64,
        "batches": [[0, 1], [1]],
    }))
    with pytest.raises(ValueError, match="unique"):
        ablation.read_probe_plan(plan)


def test_historical_training_can_partition_a_patient_between_shards(ablation):
    train = {"a": "adaptation", "b": "adaptation"}
    probe = {"c": "held_out"}
    patients = {"adaptation": "x", "held_out": "y", "other_alias": "x"}
    ablation.validate_shard_ownership([train, probe], {"held_out": True}, patients)
    with pytest.raises(ValueError, match="one shard"):
        ablation.validate_shard_ownership([train, {**probe, "d": "held_out"}], {"held_out": True}, patients)
    with pytest.raises(ValueError, match="underlying patients overlap"):
        ablation.validate_shard_ownership([train, {"d": "other_alias"}], {"other_alias": True}, patients)


def test_packet_publication_is_complete_and_does_not_replace_empty_directory(ablation, tmp_path):
    stage = tmp_path / "stage"
    stage.mkdir()
    (stage / "predictions.tsv").write_text("predictions")
    (stage / "receipt.json").write_text("receipt")
    target = tmp_path / "target"
    target.mkdir()

    with pytest.raises(FileExistsError):
        ablation.publish_packet(stage, target)
    assert list(target.iterdir()) == []
    assert {file.name for file in stage.iterdir()} == {"predictions.tsv", "receipt.json"}

    published = tmp_path / "published"
    ablation.publish_packet(stage, published)
    assert {file.name for file in published.iterdir()} == {"predictions.tsv", "receipt.json"}
    assert not stage.exists()
