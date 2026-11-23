"""Exercise the cohort low-support recount audit at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_alt2_cohort_low_support.py")

STATES = ("tumor_unavailable", "other_corrected_support",
          "tumor_templates_unresolved", "normal_unavailable",
          "normal_alt_observed", "shallow_normal_zero", "covered_normal_zero")

# (sample_id, patient_id, key, observation)
ROWS = [
    ("S1", "P1", ("chr1", 100, "A", "G"),
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 25, "normal_alt": 0}),
    ("S2", "P1", ("chr1", 200, "A", "G"),
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 3,
      "normal_depth": 19, "normal_alt": 0}),
    ("S3", "P2", ("chr2", 100, "C", "T"),
     {"tumor_depth": None, "tumor_alt": None, "tumor_alt_templates": None,
      "normal_depth": None, "normal_alt": None}),
    ("S4", "P2", ("chr2", 200, "C", "T"),
     {"tumor_depth": 30, "tumor_alt": 3, "tumor_alt_templates": 3,
      "normal_depth": 30, "normal_alt": 0}),
    ("S5", "P3", ("chr3", 100, "G", "A"),
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": None,
      "normal_depth": 30, "normal_alt": 0}),
    ("S6", "P3", ("chr3", 200, "G", "A"),
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 1,
      "normal_depth": 30, "normal_alt": 0}),
    ("S7", "P4", ("chr4", 100, "A", "C"),
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": None, "normal_alt": None}),
    ("S8", "P4", ("chr4", 200, "A", "C"),
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 30, "normal_alt": 2}),
    ("S9", "P5", ("chr5", 100, "T", "G"),
     {"tumor_depth": 40, "tumor_alt": 0, "tumor_alt_templates": 0,
      "normal_depth": 40, "normal_alt": 0}),
    ("S10", "P5", ("chr5", 200, "T", "G"),
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 20, "normal_alt": 0}),
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_frame(path, rows=None, *, reference="GRCh38", reserved=("R9",)):
    rows = ROWS if rows is None else rows
    payload = {
        "reference": reference,
        "reserved_patients": list(reserved),
        "rows": [{"sample_id": sample_id, "patient_id": patient_id,
                  "key": list(key), "unrelated_field": "ignored"}
                 for sample_id, patient_id, key, _ in rows],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def write_observations(path, rows=None, *, reference="GRCh38"):
    rows = ROWS if rows is None else rows
    payload = {
        "reference": reference,
        "rows": [{"sample_id": sample_id, "key": list(key), "unrelated_field": "ignored",
                  **observation} for sample_id, _, key, observation in rows],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def inputs(tmp_path):
    return (write_frame(tmp_path / "frame.json"),
            write_observations(tmp_path / "observations.json"))


def invoke(tmp_path, inputs, *, outdir=None, frame_sha=None, observations_sha=None):
    frame, observations = inputs
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--frame", str(frame), "--frame-sha256", frame_sha or digest(frame),
         "--observations", str(observations),
         "--observations-sha256", observations_sha or digest(observations),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def load_report(tmp_path):
    return json.loads((tmp_path / "out/report.json").read_text())


def state_of(report, sample_id):
    for row in report["rows"]:
        if row["sample_id"] == sample_id:
            return row["state"]
    raise AssertionError(f"no row for {sample_id}")


def test_report_publishes_state_and_patient_denominators(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_alt2_cohort_low_support.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["frame"]["sha256"] == digest(inputs[0])
    assert report["inputs"]["observations"]["sha256"] == digest(inputs[1])
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["policy"]["states"] == list(STATES)

    assert report["states"] == {
        "tumor_unavailable": {"rows": 1, "patients": 1},
        "other_corrected_support": {"rows": 2, "patients": 2},
        "tumor_templates_unresolved": {"rows": 2, "patients": 1},
        "normal_unavailable": {"rows": 1, "patients": 1},
        "normal_alt_observed": {"rows": 1, "patients": 1},
        "shallow_normal_zero": {"rows": 1, "patients": 1},
        "covered_normal_zero": {"rows": 2, "patients": 2},
    }
    assert report["totals"]["rows"] == 10
    assert report["totals"]["patients"] == 5
    assert report["totals"]["samples"] == 10


def test_every_row_carries_identity_key_state_and_counts(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert len(report["rows"]) == 10
    row = next(item for item in report["rows"] if item["sample_id"] == "S1")
    assert row["patient_id"] == "P1"
    assert row["key"] == ["chr1", 100, "A", "G"]
    assert row["state"] == "covered_normal_zero"
    assert row["workflow_filter"] == "Somatic"
    assert row["tumor_depth"] == 30
    assert row["tumor_alt"] == 2
    assert row["tumor_alt_templates"] == 2
    assert row["normal_depth"] == 25
    assert row["normal_alt"] == 0
    assert row["counts"] == {"tumor_depth": 30, "tumor_alt": 2,
                              "tumor_alt_templates": 2, "normal_depth": 25,
                              "normal_alt": 0}


def test_patient_state_counts_aggregate_alias_samples(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    patients = report["patients"]
    assert set(patients) == {"P1", "P2", "P3", "P4", "P5"}
    assert patients["P1"]["covered_normal_zero"] == 1
    assert patients["P1"]["shallow_normal_zero"] == 1
    assert patients["P3"]["tumor_templates_unresolved"] == 2
    assert sum(patients["P5"].values()) == 2


def test_exact_support_two_advances_past_the_tumor_checks(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert state_of(report, "S1") == "covered_normal_zero"
    assert state_of(report, "S8") == "normal_alt_observed"


def test_other_corrected_support_covers_alt_below_and_above_two(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert state_of(report, "S4") == "other_corrected_support"
    assert state_of(report, "S9") == "other_corrected_support"


def test_unavailable_tumor_is_not_zero_evidence(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    row = next(item for item in report["rows"] if item["sample_id"] == "S3")
    assert row["state"] == "tumor_unavailable"
    assert row["tumor_depth"] is None
    assert row["tumor_alt"] is None
    assert row["counts"]["tumor_depth"] is None
    zero_row = next(item for item in report["rows"] if item["sample_id"] == "S9")
    assert zero_row["tumor_depth"] == 40
    assert zero_row["tumor_alt"] == 0
    assert zero_row["state"] != "tumor_unavailable"


def test_missing_or_single_template_leaves_tumor_support_unresolved(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert state_of(report, "S5") == "tumor_templates_unresolved"
    assert state_of(report, "S6") == "tumor_templates_unresolved"


def test_unavailable_normal_stays_identifiable(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    row = next(item for item in report["rows"] if item["sample_id"] == "S7")
    assert row["state"] == "normal_unavailable"
    assert row["normal_depth"] is None
    assert row["normal_alt"] is None


def test_normal_depth_boundary_separates_shallow_from_covered(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert state_of(report, "S2") == "shallow_normal_zero"
    assert state_of(report, "S10") == "covered_normal_zero"


def test_covered_normal_zero_leads_are_reported_for_review(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    leads = report["review"]["covered_normal_zero_leads"]
    assert [(lead["sample_id"], lead["patient_id"], lead["key"])
            for lead in leads] == [("S1", "P1", ["chr1", 100, "A", "G"]),
                                   ("S10", "P5", ["chr5", 200, "T", "G"])]
    assert all(lead["workflow_filter"] == "Somatic" for lead in leads)
    assert report["review"]["training_authorized"] is False
    assert report["review"]["label_mutated"] is False
    assert report["training_authorized"] is False
    assert report["label_mutated"] is False


def test_checksum_mismatch_is_rejected(tmp_path, inputs):
    result = invoke(tmp_path, inputs, frame_sha="0" * 64)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr


def test_non_grch38_frame_is_rejected(tmp_path, inputs):
    write_frame(inputs[0], reference="GRCh37")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "GRCh38" in result.stderr


def test_non_grch38_observations_are_rejected(tmp_path, inputs):
    write_observations(inputs[1], reference="GRCh37")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "GRCh38" in result.stderr


def test_reserved_patient_overlap_is_rejected(tmp_path, inputs):
    write_frame(inputs[0], reserved=("P1",))
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "reserved" in result.stderr


def test_duplicate_sample_allele_key_is_rejected(tmp_path, inputs):
    rows = list(ROWS) + [("S1", "P1", ("chr1", 100, "A", "G"), ROWS[0][3])]
    write_frame(inputs[0], rows)
    write_observations(inputs[1], rows)
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "duplicate" in result.stderr


def test_inconsistent_sample_identity_is_rejected(tmp_path, inputs):
    rows = list(ROWS) + [("S1", "P9", ("chr1", 900, "A", "G"),
                           {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
                            "normal_depth": 30, "normal_alt": 0})]
    write_frame(inputs[0], rows)
    write_observations(inputs[1], rows)
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "sample identity" in result.stderr


def test_missing_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"] = [row for row in payload["rows"] if row["sample_id"] != "S5"]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "missing" in result.stderr


def test_extra_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"].append({"sample_id": "S1", "key": ["chr1", 999, "A", "G"],
                             "tumor_depth": 30, "tumor_alt": 2,
                             "tumor_alt_templates": 2, "normal_depth": 30,
                             "normal_alt": 0})
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "extra" in result.stderr


def test_duplicate_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"].append(dict(payload["rows"][0]))
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "duplicate" in result.stderr


def test_invalid_snv_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["key"] = ["chr1", "100", "A", "G"]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "invalid canonical SNV" in result.stderr


def test_alt_above_depth_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["tumor_alt"] = 31
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "tumor_alt" in result.stderr


def test_zero_depth_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["tumor_depth"] = 0
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "tumor_depth" in result.stderr


def test_half_null_counts_are_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["normal_depth"] = None
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "normal_depth" in result.stderr


def test_negative_template_count_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["tumor_alt_templates"] = -1
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "tumor_alt_templates" in result.stderr


def test_output_directory_must_be_fresh(tmp_path, inputs):
    outdir = tmp_path / "out"
    outdir.mkdir()
    result = invoke(tmp_path, inputs, outdir=outdir)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr


def test_successful_run_leaves_only_the_report(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == ["report.json"]



def test_frame_requires_explicit_reserved_patient_list(tmp_path, inputs):
    frame, observations = inputs
    document = json.loads(frame.read_text())
    document.pop("reserved_patients")
    frame.write_text(json.dumps(document))
    result = invoke(tmp_path, (frame, observations))
    assert result.returncode == 2
    assert "expected a reserved patient list" in result.stderr


def test_observation_requires_explicit_measurement_fields(tmp_path, inputs):
    frame, observations = inputs
    document = json.loads(observations.read_text())
    document["rows"][0].pop("tumor_alt")
    document["rows"][0].pop("tumor_depth")
    observations.write_text(json.dumps(document))
    result = invoke(tmp_path, (frame, observations))
    assert result.returncode == 2
    assert "missing measurement fields" in result.stderr
