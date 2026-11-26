"""Regression checks for exact residual label and abstention behavior."""

from pathlib import Path
import sys

import polars as pl
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))

from publish_wes_residual_labels import assign
from wes_residual_label_policy import decide


VALID = dict(verified_blood=True, donor_match=True, balanced_normal=True,
             genotype="0/1", gq=30, depth=20, archived_somatic=False)


@pytest.mark.parametrize("change, expected", [
    ({}, ("Germline", "verified_germline_evidence_complete")),
    ({"genotype": "1|0"}, ("Germline", "verified_germline_evidence_complete")),
    ({"verified_blood": None}, (None, "blood_normal_not_verified")),
    ({"donor_match": False}, (None, "donor_mismatch")),
    ({"balanced_normal": False}, (None, "balanced_normal_not_supported")),
    ({"genotype": None}, (None, "genotype_missing")),
    ({"genotype": "1/2"}, (None, "genotype_not_exact_alt")),
    ({"genotype": "./1"}, (None, "genotype_not_exact_alt")),
    ({"gq": 29}, (None, "gq_below_threshold")),
    ({"gq": 30.0}, (None, "gq_not_integer")),
    ({"depth": 19}, (None, "depth_below_threshold")),
    ({"depth": True}, (None, "depth_not_integer")),
    ({"archived_somatic": None}, (None, "archived_somatic_state_unknown")),
    ({"archived_somatic": True, "verified_blood": False}, (None, "archived_somatic_conflict")),
])
def test_weak_germline_requires_each_evidence_gate(change, expected):
    assert decide(**(VALID | change)) == expected


def test_different_allele_does_not_inherit_archive_filters():
    keys = [
        ("chr2", 123, "A", "C", "other_allele_at_anchor", []),
        ("chr2", 123, "A", "T", "conflicting_exact_filters", ["PASS", "GERMLINE"]),
        ("chr2", 124, "C", "G", "no_native_anchor", []),
    ]
    residual = pl.DataFrame(
        keys, schema=["chrom", "pos", "ref", "alt", "native_status", "original_native_filters"],
        orient="row")
    evidence = dict(verified_blood=True, donor_match=True, rows=[
        dict(allele=key[:4], balanced_normal=True, genotype=["0/1", 50, 40]) for key in keys[:2]
    ])
    result = assign(residual, evidence)
    assert result["replacement_target"].to_list() == ["Germline", None, None]
    assert result["resolution_reason"].to_list()[1:] == [
        "archived_somatic_conflict", "no_qualified_class_evidence"]
