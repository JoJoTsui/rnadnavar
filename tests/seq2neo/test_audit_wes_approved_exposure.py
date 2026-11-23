"""Exercise the approved-cache exposure schedule audit CLI at its boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_approved_exposure.py")
HELPER = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_alt2_cohort_low_support.py")

CHECKPOINT = "a" * 64


def visit(sample_id="S1", patient_id="P1", label="Reference",
          control_key=("chr2", 100, "A", "G"),
          treatment_key=("chr2", 200, "C", "T"), **overrides):
    record = {"sample_id": sample_id, "patient_id": patient_id, "label": label,
              "control_key": list(control_key), "treatment_key": list(treatment_key)}
    record.update(overrides)
    return record


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_ledger(path, steps, *, reference="GRCh38", reserved=("R9",),
                 checkpoint=CHECKPOINT):
    payload = {"reference": reference, "checkpoint_sha256": checkpoint,
               "reserved_patients": list(reserved), "steps": steps}
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def invoke(tmp_path, ledger, *, outdir=None, sha=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--ledger", str(ledger), "--ledger-sha256", sha or digest(ledger),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def load_report(tmp_path, name="out"):
    return json.loads((tmp_path / name / "report.json").read_text())


def failure(tmp_path, ledger, **kwargs):
    result = invoke(tmp_path, ledger, **kwargs)
    assert result.returncode == 2, result.stdout
    assert not (tmp_path / "out").exists()
    return result.stderr


@pytest.fixture
def ledger(tmp_path):
    return write_ledger(
        tmp_path / "ledger.json",
        [[visit(),
          visit(sample_id="S2", patient_id="P2", label="Somatic",
                control_key=("chr2", 300, "T", "C"),
                treatment_key=("chr2", 300, "T", "C")),
          visit(sample_id="S3", patient_id="P3", label="Germline",
                control_key=("chr3", 400, "G", "A"),
                treatment_key=("chr3", 400, "G", "A"))]])


def test_report_publishes_binding_and_matched_counts(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_approved_exposure.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["ledger"]["sha256"] == digest(ledger)
    assert report["checkpoint"]["checkpoint_sha256"] == CHECKPOINT
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["implementation"]["helper_sha256"] == digest(HELPER)
    assert report["policy"]["reserved_patients"] == ["R9"]
    assert report["exploratory_only"] is True
    assert report["training_authorized"] is False
    assert report["label_mutated"] is False

    step = report["steps"][0]
    assert step["visits"] == 3
    assert step["classes"] == {"Somatic": 1, "Reference": 1, "Germline": 1}
    assert step["aliases"] == 3
    assert step["donors"] == 3
    assert step["alias_visit_counts"] == {"S1": 1, "S2": 1, "S3": 1}
    assert step["donor_visit_counts"] == {"P1": 1, "P2": 1, "P3": 1}
    assert step["replaced_visits"] == 1
    assert step["unaffected_visits"] == 2
    assert step["changed_control_keys"] == [["chr2", 100, "A", "G"]]
    assert step["changed_treatment_keys"] == [["chr2", 200, "C", "T"]]
    assert step["changed_control_alleles"] == [{"sample_id": "S1",
                                                "key": ["chr2", 100, "A", "G"]}]
    assert step["net_dose"] == {"control_arm": 1, "treatment_arm": 1}
    assert step["affected_donors"] == ["P1"]
    assert step["affected_donor_count"] == 1

    totals = report["totals"]
    assert totals["steps"] == 1
    assert totals["visits"] == 3
    assert totals["alias_visit_counts"] == {"S1": 1, "S2": 1, "S3": 1}
    assert totals["donor_visit_counts"] == {"P1": 1, "P2": 1, "P3": 1}
    assert totals["replaced_visits"] == 1
    assert totals["distinct_effective_dose"] == {"control_arm": 1, "treatment_arm": 1}
    assert totals["distinct_net_exposure"] == {"control_arm": 1, "treatment_arm": 1}
    assert totals["affected_donors"] == 1


def test_report_is_deterministic_across_runs(tmp_path, ledger):
    first = invoke(tmp_path, ledger)
    assert first.returncode == 0, first.stderr
    payload = (tmp_path / "out/report.json").read_bytes()
    second = invoke(tmp_path, ledger, outdir=tmp_path / "out2")
    assert second.returncode == 0, second.stderr
    assert (tmp_path / "out2/report.json").read_bytes() == payload


def test_a_visit_may_repeat_across_steps(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit()], [visit(), visit(sample_id="S2", patient_id="P2", label="Somatic",
                                   control_key=("chr2", 300, "T", "C"),
                                   treatment_key=("chr2", 300, "T", "C"))]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert [step["step"] for step in report["steps"]] == [0, 1]
    assert report["steps"][0]["visits"] == 1
    assert report["steps"][1]["visits"] == 2
    assert report["totals"]["visits"] == 3
    assert report["totals"]["replaced_visits"] == 2
    assert report["totals"]["distinct_effective_dose"] == {"control_arm": 1,
                                                            "treatment_arm": 1}


def test_only_reference_visits_may_change_key(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(label="Somatic")]])
    assert "only Reference visits" in failure(tmp_path, ledger)

    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(label="Germline")]])
    assert "only Reference visits" in failure(tmp_path, ledger)


def test_a_replacement_must_stay_on_the_same_chromosome(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(treatment_key=("chr3", 200, "C", "T"))]])
    assert "stay on chromosome" in failure(tmp_path, ledger)


def test_a_held_alias_maps_to_exactly_one_donor(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(sample_id="S1", patient_id="P1"),
          visit(sample_id="S1", patient_id="P2",
                control_key=("chr2", 300, "T", "C"),
                treatment_key=("chr2", 300, "T", "C"))]])
    assert "alias" in failure(tmp_path, ledger)


def test_a_held_alias_keeps_its_donor_in_the_report(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(sample_id="S1", patient_id="P1"),
          visit(sample_id="S1", patient_id="P1", label="Somatic",
                control_key=("chr2", 300, "T", "C"),
                treatment_key=("chr2", 300, "T", "C"))]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["aliases"] == {"S1": "P1"}
    assert report["steps"][0]["aliases"] == 1
    assert report["steps"][0]["donors"] == 1
    assert report["totals"]["aliases"] == 1
    assert report["totals"]["donors"] == 1


def test_count_invariants_hold_across_steps(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(),
          visit(sample_id="S2", patient_id="P2", label="Somatic",
                control_key=("chr2", 300, "T", "C"),
                treatment_key=("chr2", 300, "T", "C"))],
         [visit(),
          visit(sample_id="S3", patient_id="P3", label="Reference",
                control_key=("chr5", 700, "A", "T"),
                treatment_key=("chr5", 800, "G", "C"))]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    totals = report["totals"]
    assert sum(step["visits"] for step in report["steps"]) == totals["visits"]
    assert sum(step["replaced_visits"] for step in report["steps"]) == totals["replaced_visits"]
    assert sum(step["unaffected_visits"] for step in report["steps"]) == \
        totals["unaffected_visits"]
    for step in report["steps"]:
        assert step["replaced_visits"] + step["unaffected_visits"] == step["visits"]
        assert step["distinct_changed_control_keys"] == step["replaced_visits"]
        assert step["distinct_changed_treatment_keys"] == step["replaced_visits"]
        assert step["affected_donor_count"] <= step["donors"]
        assert sum(step["classes"].values()) == step["visits"]
        assert sum(step["alias_visit_counts"].values()) == step["visits"]
        assert sum(step["donor_visit_counts"].values()) == step["visits"]
        assert step["net_dose"]["control_arm"] <= step["distinct_changed_control_keys"]
        assert step["net_dose"]["treatment_arm"] <= step["distinct_changed_treatment_keys"]
    assert totals["distinct_effective_dose"]["control_arm"] == \
        len(report["changed_control_keys"])
    assert totals["distinct_effective_dose"]["treatment_arm"] == \
        len(report["changed_treatment_keys"])
    assert report["changed_control_keys"] == [["chr2", 100, "A", "G"],
                                              ["chr5", 700, "A", "T"]]
    assert report["changed_treatment_keys"] == [["chr2", 200, "C", "T"],
                                                ["chr5", 800, "G", "C"]]
    assert report["affected_donors"] == ["P1", "P3"]


def test_an_exact_key_is_unique_within_one_arm_of_one_step(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(),
          visit(sample_id="S2", patient_id="P2",
                control_key=("chr2", 100, "A", "G"),
                treatment_key=("chr2", 900, "C", "T"))]])
    assert "duplicate exact key" in failure(tmp_path, ledger)


def test_an_exact_key_may_repeat_across_steps(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit()], [visit()]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["totals"]["visits"] == 2
    assert report["totals"]["replaced_visits"] == 2


def test_checksum_mismatch_is_refused(tmp_path, ledger):
    result = invoke(tmp_path, ledger, sha="b" * 64)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr
    assert not (tmp_path / "out").exists()


def test_output_directory_must_be_fresh(tmp_path, ledger):
    (tmp_path / "out").mkdir()
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "fresh" in result.stderr


def test_a_reserved_donor_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [[visit(patient_id="R9")]])
    assert "reserved donor" in failure(tmp_path, ledger)


def test_an_empty_plan_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [])
    assert "nonempty step list" in failure(tmp_path, ledger)

    ledger = write_ledger(tmp_path / "ledger.json", [[]])
    assert "nonempty visit list" in failure(tmp_path, ledger)


def test_a_plan_without_changes_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(treatment_key=("chr2", 100, "A", "G"))]])
    assert "at least one replaced visit" in failure(tmp_path, ledger)


def test_a_contradictory_class_across_arms_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(label="Reference")],
         [visit(label="Somatic", treatment_key=("chr2", 100, "A", "G"))]])
    assert "contradictory class" in failure(tmp_path, ledger)


def test_a_key_outside_the_primary_train_chromosomes_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(control_key=("chr1", 100, "A", "G"),
                treatment_key=("chr1", 100, "A", "G"))]])
    assert "primary train chromosome" in failure(tmp_path, ledger)


def test_a_malformed_key_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(control_key=("chr2", 100, "A", "A"),
                treatment_key=("chr2", 100, "A", "A"))]])
    assert "canonical SNV" in failure(tmp_path, ledger)


def test_a_malformed_label_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [[visit(label="Unknown")]])
    assert "label" in failure(tmp_path, ledger)


def test_a_missing_visit_field_is_rejected(tmp_path):
    broken = visit()
    del broken["treatment_key"]
    ledger = write_ledger(tmp_path / "ledger.json", [[broken]])
    assert "missing visit fields" in failure(tmp_path, ledger)


def test_a_non_grch38_reference_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [[visit()]], reference="hg19")
    assert "GRCh38" in failure(tmp_path, ledger)


def test_a_malformed_checkpoint_digest_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [[visit()]], checkpoint="nope")
    assert "checkpoint_sha256" in failure(tmp_path, ledger)


def test_matched_alias_and_donor_visit_counts_are_published_per_step_and_total(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(),
          visit(sample_id="S1", patient_id="P1", label="Somatic",
                control_key=("chr2", 300, "T", "C"),
                treatment_key=("chr2", 300, "T", "C"))],
         [visit(sample_id="S1", patient_id="P1"),
          visit(sample_id="S2", patient_id="P2", label="Germline",
                control_key=("chr3", 400, "G", "A"),
                treatment_key=("chr3", 400, "G", "A"))]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["steps"][0]["alias_visit_counts"] == {"S1": 2}
    assert report["steps"][0]["donor_visit_counts"] == {"P1": 2}
    assert report["steps"][1]["alias_visit_counts"] == {"S1": 1, "S2": 1}
    assert report["steps"][1]["donor_visit_counts"] == {"P1": 1, "P2": 1}
    assert report["totals"]["alias_visit_counts"] == {"S1": 3, "S2": 1}
    assert report["totals"]["donor_visit_counts"] == {"P1": 3, "P2": 1}
    assert sum(report["totals"]["alias_visit_counts"].values()) == \
        report["totals"]["visits"]
    assert sum(report["totals"]["donor_visit_counts"].values()) == \
        report["totals"]["visits"]


def test_effective_dose_counts_sample_bound_alleles_across_donors(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(sample_id="S1", patient_id="P1")],
         [visit(sample_id="S2", patient_id="P2",
                treatment_key=("chr2", 300, "T", "C"))]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["changed_control_keys"] == [["chr2", 100, "A", "G"]]
    assert report["totals"]["distinct_effective_dose"]["control_arm"] == 2
    assert report["totals"]["distinct_effective_dose"]["treatment_arm"] == 2
    assert report["changed_control_alleles"] == [
        {"sample_id": "S1", "key": ["chr2", 100, "A", "G"]},
        {"sample_id": "S2", "key": ["chr2", 100, "A", "G"]}]
    assert report["totals"]["distinct_net_exposure"] == {"control_arm": 2,
                                                          "treatment_arm": 2}


def test_one_donor_reusing_one_key_across_steps_keeps_one_effective_key(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(sample_id="S1", patient_id="P1")],
         [visit(sample_id="S1", patient_id="P1",
                treatment_key=("chr2", 300, "T", "C"))]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["totals"]["replaced_visits"] == 2
    assert report["totals"]["distinct_effective_dose"]["control_arm"] == 1
    assert report["totals"]["distinct_effective_dose"]["treatment_arm"] == 2
    assert report["steps"][0]["net_dose"] == {"control_arm": 1, "treatment_arm": 1}
    assert report["steps"][1]["net_dose"] == {"control_arm": 1, "treatment_arm": 1}


def test_swapping_two_reference_visits_reports_no_net_dose(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [[visit(sample_id="S1", patient_id="P1",
                control_key=("chr2", 100, "A", "G"),
                treatment_key=("chr2", 200, "C", "T"))],
         [visit(sample_id="S1", patient_id="P1",
                control_key=("chr2", 200, "C", "T"),
                treatment_key=("chr2", 100, "A", "G"))]])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["totals"]["replaced_visits"] == 2
    assert report["totals"]["distinct_effective_dose"] == {"control_arm": 2,
                                                            "treatment_arm": 2}
    assert report["totals"]["distinct_net_exposure"] == {"control_arm": 0,
                                                          "treatment_arm": 0}
