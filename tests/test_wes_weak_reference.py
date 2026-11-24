import importlib.util
from pathlib import Path

import pytest


script = Path(__file__).parents[1] / "bin" / "package_wes_weak_reference.py"
spec = importlib.util.spec_from_file_location(script.stem, script)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


@pytest.mark.parametrize(("override", "expected"), [
    ({}, "eligible"),
    ({"tumor": [19, 17, 2, 0]}, "profile"),
    ({"normal": [20, 19, 1, 0]}, "profile"),
    ({"normal": [19, 19, 0, 0]}, "profile"),
    ({"all_discordant": False}, "incomplete_pairs"),
    ({"reciprocal_discordant_templates": 1}, "incomplete_pairs"),
    ({"older_index": True}, "older_dna_index"),
    ({"rna_alt": 1}, "rna_conflict"),
])
def test_weak_reference_gate(override, expected):
    evidence = {
        "tumor": [20, 18, 2, 0], "normal": [20, 20, 0, 0],
        "all_discordant": True, "raw_alt_templates": 2,
        "reciprocal_discordant_templates": 2, "older_index": False, "rna_alt": 0,
    }
    assert module.weak_reference_reason(**{**evidence, **override}) == expected


def test_evidence_gate_is_score_independent_and_keeps_default_label_unset():
    shared = {
        "sample_id": "s", "key": ["chr1", 1, "A", "C"], "older_dna_index": False,
        "raw_ALT_templates": 2, "paired_REF_ALT_templates": 2, "training_target": None,
    }
    rna = {"read_depth": 0, "allele_counts": {}}
    native = {
        **shared, "original_RNA_observations": rna, "native_precap_tumor": [20, 18, 2, 0],
        "native_precap_normal": [20, 20, 0, 0], "native_stage": "scored", "frozen_prediction": "Somatic",
    }
    evidence = {
        **shared, "support": {"tumor_rna": rna}, "all_focal_ALT_confined_to_discordant_mates": True,
    }
    selected, = module.build_rows([native], [evidence], [])
    assert selected["training_target"] is None and selected["biological_target"] is None
    assert selected["weak_target"] is None and selected["rna_observed"] is False
    selected["donor_id"] = "one"
    second = {**selected, "sample_id": "second", "donor_id": "two"}
    third = {**selected, "sample_id": "third", "donor_id": "two"}
    packet = {"ledger": [selected, second, third]}
    module.finalize_measurements(packet, {
        ("s", ("chr1", 1, "A", "C")): (20, 2, 2, 0, 2),
        ("second", ("chr1", 1, "A", "C")): (20, 2, 2, 0, 2),
        ("third", ("chr1", 1, "A", "C")): (20, 2, 2, 0, 1),
    })
    assert [row["weak_target"] for row in packet["rows"]] == [0, 0]
    assert packet["admission_counts"] == {"eligible": 2, "reciprocal_reference_mates_unverified": 1}
    with pytest.raises(ValueError, match="intersects"):
        module.build_rows([native], [evidence], [native])
    with pytest.raises(ValueError, match="differ"):
        module.build_rows([native], [{**evidence, "paired_REF_ALT_templates": 1}], [])
