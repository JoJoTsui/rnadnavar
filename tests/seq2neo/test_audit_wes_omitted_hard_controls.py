"""Exercise the omitted hard control screening CLI at its command boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_omitted_hard_controls.py")

CHECKPOINT = "a" * 64


def row(sample_id="S1", patient_id="P1", key=("chr2", 100, "A", "G"), **overrides):
    record = {"sample_id": sample_id, "patient_id": patient_id, "key": list(key),
              "stage": "scored", "tumor_alt": 2, "normal_depth": 30, "normal_alt": 0,
              "prediction": "Somatic"}
    record.update(overrides)
    return record


def stage_row(stage, sample_id="S1", patient_id="P1", key=("chr2", 100, "A", "G"),
               **overrides):
    """Return one non-scored row, whose measurements are all null."""
    record = {"sample_id": sample_id, "patient_id": patient_id, "key": list(key),
              "stage": stage, "tumor_alt": None, "normal_depth": None,
              "normal_alt": None, "prediction": None}
    record.update(overrides)
    return record


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_ledger(path, rows, *, reference="GRCh38", reserved=("R9",),
                 checkpoint=CHECKPOINT):
    payload = {"reference": reference, "checkpoint_sha256": checkpoint,
               "reserved_patients": list(reserved), "rows": list(rows)}
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def invoke(tmp_path, ledger, *, outdir=None, sha=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--ledger", str(ledger), "--ledger-sha256", sha or digest(ledger),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def load_report(tmp_path):
    return json.loads((tmp_path / "out/report.json").read_text())


def failure(tmp_path, ledger, **kwargs):
    result = invoke(tmp_path, ledger, **kwargs)
    assert result.returncode == 2, result.stdout
    assert not (tmp_path / "out").exists()
    return result.stderr


@pytest.fixture
def ledger(tmp_path):
    return write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr3", 200, "C", "T"), prediction="Reference"),
         row(key=("chr4", 300, "G", "A"), prediction="Germline")])


def test_report_publishes_scope_provenance_and_binding(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_alt2_omitted_hard_controls.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["ledger"]["sha256"] == digest(ledger)
    assert report["checkpoint"]["checkpoint_sha256"] == CHECKPOINT
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["provenance"]["reserved_patients_excluded"] == ["R9"]
    assert report["exploratory_only"] is True
    assert report["training_authorized"] is False
    assert report["label_mutated"] is False


def test_review_queue_keeps_only_somatic_rows_with_two_tumor_alt_reads(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr2", 101, "A", "G"), tumor_alt=3),
         row(key=("chr2", 102, "A", "G"), prediction="Reference"),
         row(key=("chr2", 103, "A", "G"), prediction="Germline")])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    candidates = report["review_candidates"]
    assert len(candidates) == 1
    assert candidates[0]["review_key"] == "chr2:100 A>G"
    assert candidates[0]["key"] == ["chr2", 100, "A", "G"]
    assert candidates[0]["sample_id"] == "S1"
    assert candidates[0]["patient_id"] == "P1"
    assert candidates[0]["prediction"] == "Somatic"


def test_class_totals_are_conditional_on_eligibility(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr2", 101, "A", "G"), prediction="Reference"),
         row(key=("chr2", 102, "A", "G"), prediction="Germline"),
         row(key=("chr2", 103, "A", "G"), prediction="Somatic", normal_depth=10,
             normal_alt=0)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    totals = report["attrition"]["class_totals"]
    assert totals["eligible"] == {"Reference": 1, "Germline": 1, "Somatic": 1}
    assert totals["ineligible"] == {"Reference": 0, "Germline": 0, "Somatic": 1}
    assert len(report["review_candidates"]) == 1


def test_attrition_reports_every_stage_loss_in_sequence(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         stage_row("not_nominated", key=("chr2", 101, "A", "G")),
         stage_row("not_prepared", key=("chr2", 102, "A", "G")),
         stage_row("not_prepared", key=("chr2", 103, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    attrition = report["attrition"]
    assert attrition["total_rows"] == 4
    assert attrition["nomination"]["failed"] == 1
    assert attrition["nomination"]["passed"] == 3
    assert attrition["preparation"]["failed"] == 2
    assert attrition["preparation"]["passed"] == 1
    assert attrition["scored_rows"] == 1
    assert attrition["eligible_scored_rows"] == 1
    assert attrition["review_candidates"] == 1

    steps = {step["step"]: step for step in attrition["steps"]}
    assert [step["step"] for step in attrition["steps"]] == [
        "nomination", "preparation", "scoring", "normal_evidence", "tumor_alt_gate",
        "class_screening"]
    assert steps["nomination"]["input"] == 4
    assert steps["nomination"]["passed"] == 3
    assert steps["preparation"]["input"] == 3
    assert steps["preparation"]["passed"] == 1
    assert steps["scoring"]["passed"] == 1
    assert steps["normal_evidence"]["passed"] == 1
    assert steps["tumor_alt_gate"]["input"] == 1
    assert steps["tumor_alt_gate"]["failed"] == 0
    assert steps["tumor_alt_gate"]["passed"] == 1
    assert steps["class_screening"]["review_candidates"] == 1
    assert steps["class_screening"]["measured_negatives"] == 0


def test_unavailable_normal_is_separate_from_a_measured_shallow_normal(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), normal_depth=None, normal_alt=None),
         row(key=("chr2", 101, "A", "G"), normal_depth=0, normal_alt=0),
         row(key=("chr2", 102, "A", "G"), normal_depth=30, normal_alt=1)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    normal = report["attrition"]["normal_evidence"]
    assert normal["unavailable"] == 1
    assert normal["low"] == 1
    assert normal["alt_observed"] == 1
    assert normal["eligible"] == 0
    assert report["review_candidates"] == []
    outcomes = {(tuple(item["key"])): item["outcome"] for item in report["row_outcomes"]}
    assert outcomes[("chr2", 100, "A", "G")] == "normal_unavailable"
    assert outcomes[("chr2", 101, "A", "G")] == "low_normal"
    assert outcomes[("chr2", 102, "A", "G")] == "normal_alt_observed"


def test_a_non_somatic_scored_row_is_a_measured_negative(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), prediction="Reference")])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["review_candidates"] == []
    assert report["attrition"]["class_totals"]["eligible"]["Reference"] == 1
    assert report["row_outcomes"][0]["outcome"] == "measured_negative"


def test_donor_isolation_keeps_donors_separate(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(sample_id="S1", patient_id="P1", key=("chr2", 100, "A", "G")),
         row(sample_id="S2", patient_id="P2", key=("chr2", 100, "A", "G")),
         row(sample_id="S3", patient_id="P3", key=("chr5", 500, "T", "C"),
             prediction="Reference")])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert list(report["donors"]) == ["P1", "P2", "P3"]
    assert report["donors"]["P1"]["rows"] == 1
    assert report["donors"]["P1"]["review_candidates"] == 1
    assert report["donors"]["P3"]["review_candidates"] == 0
    assert list(report["aliases"]) == ["S1", "S2", "S3"]
    assert report["aliases"]["S2"]["rows"] == 1
    assert report["aliases"]["S2"]["review_candidates"] == 1


def test_rows_and_keys_are_deterministic_across_runs(tmp_path, ledger):
    first = invoke(tmp_path, ledger)
    assert first.returncode == 0, first.stderr
    payload = (tmp_path / "out/report.json").read_bytes()
    second = invoke(tmp_path, ledger, outdir=tmp_path / "out2")
    assert second.returncode == 0, second.stderr
    second_payload = (tmp_path / "out2/report.json").read_bytes()
    assert payload == second_payload

    report = load_report(tmp_path)
    keys = [item["review_key"] for item in report["review_candidates"]]
    assert keys == sorted(keys)
    assert report["review_candidates"] == sorted(
        report["review_candidates"], key=lambda item: (item["sample_id"], item["key"]))


def test_empty_row_list_is_reported_with_zero_counts(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["review_candidates"] == []
    assert report["row_outcomes"] == []
    assert report["attrition"]["total_rows"] == 0
    assert report["attrition"]["scored_rows"] == 0
    assert report["totals"]["review_candidates"] == 0


def test_output_directory_must_be_fresh(tmp_path, ledger):
    (tmp_path / "out").mkdir()
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "fresh" in result.stderr


def test_checksum_mismatch_is_refused(tmp_path, ledger):
    result = invoke(tmp_path, ledger, sha="b" * 64)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr
    assert not (tmp_path / "out").exists()


def test_reserved_donor_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(patient_id="R9")])
    assert "reserved patient" in failure(tmp_path, ledger)


def test_inconsistent_sample_alias_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(sample_id="S1", patient_id="P1", key=("chr2", 100, "A", "G")),
         row(sample_id="S1", patient_id="P2", key=("chr2", 101, "A", "G"))])
    assert "alias" in failure(tmp_path, ledger)


def test_duplicate_sample_allele_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")), row(key=("chr2", 100, "A", "G"))])
    assert "duplicate" in failure(tmp_path, ledger)


def test_boolean_counts_are_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [row(normal_depth=True, normal_alt=False)])
    assert "normal" in failure(tmp_path, ledger)


def test_negative_count_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(tumor_alt=-1)])
    assert "tumor_alt" in failure(tmp_path, ledger)


def test_normal_alt_above_depth_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [row(normal_depth=5, normal_alt=6)])
    assert "normal" in failure(tmp_path, ledger)


def test_half_null_normal_pair_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [row(normal_depth=None, normal_alt=0)])
    assert "normal" in failure(tmp_path, ledger)


def test_unknown_stage_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(stage="scored_again")])
    assert "stage" in failure(tmp_path, ledger)


def test_scored_row_without_prediction_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(prediction=None)])
    assert "prediction" in failure(tmp_path, ledger)


def test_non_scored_row_with_prediction_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [stage_row("not_prepared", prediction="Somatic")])
    assert "prediction" in failure(tmp_path, ledger)


def test_non_scored_row_with_a_measurement_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [stage_row("not_prepared", tumor_alt=2)])
    assert "tumor_alt" in failure(tmp_path, ledger)

    ledger = write_ledger(tmp_path / "ledger.json",
                          [stage_row("not_nominated", normal_depth=30, normal_alt=0)])
    assert "normal" in failure(tmp_path, ledger)

    ledger = write_ledger(tmp_path / "ledger.json",
                          [stage_row("not_prepared", normal_alt=3)])
    assert "normal_alt" in failure(tmp_path, ledger)


def test_tumor_alt_gate_rejects_every_count_but_exactly_two(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), tumor_alt=2),
         row(key=("chr2", 101, "A", "G"), tumor_alt=1),
         row(key=("chr2", 102, "A", "G"), tumor_alt=3),
         row(key=("chr2", 103, "A", "G"), tumor_alt=0)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    gate = report["attrition"]["tumor_alt_gate"]
    assert gate["input"] == 4
    assert gate["failed"] == 3
    assert gate["passed"] == 1
    outcomes = {tuple(item["key"]): item["outcome"] for item in report["row_outcomes"]}
    assert outcomes[("chr2", 100, "A", "G")] == "review_candidate"
    assert outcomes[("chr2", 101, "A", "G")] == "tumor_alt_not_two"
    assert outcomes[("chr2", 102, "A", "G")] == "tumor_alt_not_two"
    assert outcomes[("chr2", 103, "A", "G")] == "tumor_alt_not_two"
    assert len(report["review_candidates"]) == 1


def test_a_row_that_fails_a_gate_is_not_a_measured_negative(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), prediction="Reference", tumor_alt=3),
         row(key=("chr2", 101, "A", "G"), prediction="Reference", normal_depth=10),
         row(key=("chr2", 102, "A", "G"), prediction="Germline")])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["attrition"]["measured_negatives"] == 1
    totals = report["attrition"]["class_totals"]
    assert totals["eligible"] == {"Reference": 0, "Germline": 1, "Somatic": 0}
    assert totals["ineligible"] == {"Reference": 2, "Germline": 0, "Somatic": 0}
    assert totals["scored"] == {"Reference": 2, "Germline": 1, "Somatic": 0}
    assert report["attrition"]["eligible_scored_rows"] == 1
    assert report["attrition"]["ineligible_scored_rows"] == 2


def test_class_step_accounting_is_exact(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr2", 101, "A", "G"), prediction="Reference"),
         row(key=("chr2", 102, "A", "G"), prediction="Germline"),
         row(key=("chr2", 103, "A", "G"), tumor_alt=5),
         row(key=("chr2", 104, "A", "G"), normal_depth=0, normal_alt=0),
         stage_row("not_nominated", key=("chr2", 105, "A", "G")),
         stage_row("not_prepared", key=("chr2", 106, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    steps = report["attrition"]["steps"]
    for previous, current in zip(steps, steps[1:]):
        assert current["input"] == previous["passed"]
    assert steps[-1]["review_candidates"] + steps[-1]["measured_negatives"] == \
        steps[-1]["input"]
    assert steps[3]["failed"] == 1
    assert steps[4]["failed"] == 1
    assert steps[4]["passed"] == 3
    assert report["attrition"]["measured_negatives"] == 2
    assert len(report["review_candidates"]) == 1


def test_non_primary_chromosome_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(key=("chr1", 100, "A", "G"))])
    assert "primary train chromosome" in failure(tmp_path, ledger)


def test_non_grch38_reference_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row()], reference="hg19")
    assert "GRCh38" in failure(tmp_path, ledger)


def test_malformed_checkpoint_digest_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row()], checkpoint="nope")
    assert "checkpoint_sha256" in failure(tmp_path, ledger)


def test_missing_row_field_is_rejected(tmp_path):
    broken = row()
    del broken["normal_alt"]
    ledger = write_ledger(tmp_path / "ledger.json", [broken])
    assert "missing field" in failure(tmp_path, ledger)
