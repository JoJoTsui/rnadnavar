import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from resolve_wes_training_label import resolve_training_label


def resolve(**kwargs):
    defaults = {"baseline": None, "native": None, "fit_verified": True,
                "novelty_verified": True, "feature_verified": True}
    return resolve_training_label(**(defaults | kwargs))


@pytest.mark.parametrize("target,route", [
    ("Germline", "constitutional_genotype"),
    ("Reference", "paired_callable_reference"),
    ("Somatic", "orthogonal_tumor_with_normal_exclusion"),
])
def test_verified_route_admits_without_or_with_compatible_nomination(target, route):
    matching = {"baseline": "Somatic"} if target == "Somatic" else {"native": target}
    for proposal in ({}, matching):
        assert resolve(verified_routes=[route], **proposal)["target"] == target


def test_native_nomination_is_reproduced_without_automatic_promotion():
    result = resolve(native="Reference")
    assert result["original_nomination"] == "Reference" and result["target"] is None
    assert resolve(baseline="NoConsensus")["target"] is None


def test_original_somatic_precedence_blocks_negative():
    result = resolve(baseline="Somatic", native="Reference",
                     verified_routes=["paired_callable_reference"])
    assert result["reason"] == "class_or_evidence_conflict"
    assert result["target"] is None


def test_frozen_disagreement_is_recorded_without_mutating_target():
    result = resolve(frozen_target="Somatic", native="Germline",
                     verified_routes=["constitutional_genotype"])
    assert result["target"] == "Somatic"
    assert result["reason"] == "frozen_label_disagreement"


@pytest.mark.parametrize("gate", ["fit_verified", "feature_verified", "novelty_verified"])
def test_requires_verified_fit_novelty_and_stage(gate):
    assert resolve(verified_routes=["constitutional_genotype"], **{gate: 1})["target"] is None


def test_indels_require_exact_haplotype_check():
    inputs = {"verified_routes": ["paired_callable_reference"], "indel": True}
    assert resolve(**inputs)["target"] is None
    assert resolve(**inputs, haplotype_verified=True)["target"] == "Reference"


def test_unknown_or_disagreeing_routes_fail_closed():
    with pytest.raises(ValueError, match="unknown verified evidence route"):
        resolve(verified_routes=["deepsomatic_score"])
    assert resolve(verified_routes=["constitutional_genotype", "paired_callable_reference"])["target"] is None
