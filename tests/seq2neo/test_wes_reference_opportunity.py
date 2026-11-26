import sys
from pathlib import Path

import polars as pl
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from audit_wes_reference_opportunity import allele_kind, role_evidence


@pytest.mark.parametrize(("ref", "alt", "kind"), [
    ("A", "G", "SNV"), ("AC", "A", "deletion"), ("T", "TAC", "insertion"),
])
def test_classifies_supported_alleles(ref, alt, kind):
    assert allele_kind(ref, alt) == kind


@pytest.mark.parametrize(("ref", "alt"), [("AT", "GC"), ("T", "<INS>"), ("CC", "A"), ("A", "A")])
def test_rejects_unsupported_alleles(ref, alt):
    with pytest.raises(ValueError):
        allele_kind(ref, alt)


def test_reference_evidence_keeps_only_clean_nonzero_counts():
    counts = pl.DataFrame({
        "tumor_ref": [59, 59, 59, 59, 0, None, 61],
        "tumor_alt": [0, 1, 0, 0, 0, 0, 0],
        "tumor_ambiguous": [0, 0, 0, 1, 0, 0, 0],
        "tumor_depth": [59, 60, 60, 59, 0, 0, 59],
    })
    assert counts.select(role_evidence("tumor", False)).rows() == [
        (59, "ref_only"), (None, "focal_alt"), (None, "other"),
        (None, "ambiguous"), (None, "zero_depth"),
        (None, "missing_or_invalid"), (None, "missing_or_invalid"),
    ]


def test_indels_require_clean_haplotypes():
    counts = pl.DataFrame({
        "normal_haplotype_evidence": [
            {"ref": 300, "alt": 0, "other": 0, "ambiguous": 0},
            {"ref": 300, "alt": 0, "other": 1, "ambiguous": 0},
            {"ref": 300, "alt": 0, "other": 0, "ambiguous": 1},
            None,
        ],
    })
    assert counts.select(role_evidence("normal", True)).rows() == [
        (300, "ref_only"), (None, "other"), (None, "ambiguous"),
        (None, "missing_or_invalid"),
    ]
