"""Exercise the DeepSomatic representation comparison at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_deepsomatic_representation.py")

# (sample_id, patient_id, key, pool, approved, cache_state, cache_label,
#  raw_state, raw_labels)
ROWS = [
    ("S1", "P1", ("chr1", 100, "A", "G"), "train", "Somatic", "measured",
     "Somatic", "measured", ["Somatic"]),
    ("S2", "P1", ("chr1", 200, "C", "T"), "train", "Somatic", "measured",
     "Somatic", "measured", ["Somatic"]),
    ("S2B", "P1", ("chr1", 300, "G", "A"), "train", "Germline", "measured",
     "Germline", "measured", ["Germline"]),
    ("S3", "P2", ("chr2", 100, "A", "T"), "train", "Somatic", "outside_split",
     None, "unmeasured", []),
    ("S4", "P2", ("chr2", 200, "T", "A"), "train", None, "unmeasured", None,
     "unmeasured", []),
    ("S5", "P3", ("chr3", 100, "C", "G"), "train", "Reference", "measured",
     None, "measured", []),
    ("S6", "P4", ("chr4", 100, "G", "T"), "held", "Somatic", "measured",
     "Somatic", "measured", ["Somatic"]),
    ("S7", "P4", ("chr4", 200, "A", "C"), "held", "Reference", "measured",
     "Reference", "measured", ["Reference"]),
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_ledger(path, rows=None, *, reference="GRCh38"):
    rows = ROWS if rows is None else rows
    payload = {
        "reference": reference,
        "rows": [{"sample_id": sample_id, "patient_id": patient_id,
                  "key": list(key), "pool": pool, "approved_label": approved,
                  "cache_state": cache_state, "cache_label": cache_label,
                  "raw_state": raw_state, "raw_labels": list(raw_labels),
                  "unrelated_field": "ignored"}
                 for (sample_id, patient_id, key, pool, approved, cache_state,
                      cache_label, raw_state, raw_labels) in rows],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")
    return path


def invoke(tmp_path, ledger, *, outdir=None, ledger_sha=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--ledger", str(ledger),
         "--ledger-sha256", ledger_sha or digest(ledger),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def load_report(tmp_path, outdir=None):
    return json.loads(((outdir or tmp_path / "out") / "report.json").read_text())


def test_report_publishes_pool_totals_and_bindings(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json")
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_deepsomatic_representation.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["ledger"]["sha256"] == digest(ledger)
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)

    train = report["pools"]["train"]
    assert train["rows"] == 6
    assert train["patients"] == 3
    held = report["pools"]["held"]
    assert held["rows"] == 2
    assert held["patients"] == 1

    assert train["approved_labels"] == {
        "Somatic": {"rows": 3, "patients": 2},
        "Germline": {"rows": 1, "patients": 1},
        "Reference": {"rows": 1, "patients": 1},
        "null": {"rows": 1, "patients": 1},
    }
    assert train["cache_states"] == {
        "measured": {"rows": 4, "patients": 2},
        "outside_split": {"rows": 1, "patients": 1},
        "unmeasured": {"rows": 1, "patients": 1},
    }
    assert train["cache_labels"] == {
        "Somatic": {"rows": 2, "patients": 1},
        "Germline": {"rows": 1, "patients": 1},
        "null": {"rows": 3, "patients": 2},
    }
    assert train["raw_states"] == {
        "measured": {"rows": 4, "patients": 2},
        "unmeasured": {"rows": 2, "patients": 1},
    }
    assert train["raw_label_sets"] == {
        "measured:Germline": {"rows": 1, "patients": 1},
        "measured:(none)": {"rows": 1, "patients": 1},
        "measured:Somatic": {"rows": 2, "patients": 1},
        "unmeasured:(none)": {"rows": 2, "patients": 1},
    }
    assert train["joint_outcomes"] == {
        "approved=Germline|cache_state=measured|cache_label=Germline|"
        "raw=measured:Germline": {"rows": 1, "patients": 1},
        "approved=null|cache_state=unmeasured|cache_label=null|"
        "raw=unmeasured:(none)": {"rows": 1, "patients": 1},
        "approved=Reference|cache_state=measured|cache_label=null|"
        "raw=measured:(none)": {"rows": 1, "patients": 1},
        "approved=Somatic|cache_state=measured|cache_label=Somatic|"
        "raw=measured:Somatic": {"rows": 2, "patients": 1},
        "approved=Somatic|cache_state=outside_split|cache_label=null|"
        "raw=unmeasured:(none)": {"rows": 1, "patients": 1},
    }


def test_alias_samples_count_as_one_patient_but_keep_their_keys(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json")
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    train = report["pools"]["train"]
    assert train["patients"] == 3
    assert train["samples"] == 6
    # Two aliases of P1 contribute two distinct rows and two distinct keys.
    somatic = train["approved_labels"]["Somatic"]
    assert somatic == {"rows": 3, "patients": 2}

    keys = [entry["sample_id"] for entry in
            train["differences"]["outside_approved_somatic"]["keys"]]
    assert keys == ["S2B", "S4", "S5"]


def test_unmeasured_differs_from_observed_absence(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json")
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    train = report["pools"]["train"]
    # A measured raw scan with no decoded record is an observed absence and is
    # never classified as Reference.
    assert train["raw_label_sets"]["measured:(none)"] == {"rows": 1, "patients": 1}
    assert "Reference" not in train["raw_label_sets"]["measured:(none)"]
    assert train["raw_states"]["unmeasured"] == {"rows": 2, "patients": 1}
    assert train["raw_label_sets"]["unmeasured:(none)"] == {"rows": 2, "patients": 1}

    row = next(item for item in report["rows"]
               if item["sample_id"] == "S5")
    assert row["raw_state"] == "measured"
    assert row["raw_labels"] == []
    assert row["approved_label"] == "Reference"


def test_label_differences_and_exact_denominators(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json")
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    differences = report["differences"]
    assert differences["denominators"] == {
        "rows": 8,
        "samples": 8,
        "patients": 4,
        "approved_somatic_rows": 4,
        "cache_measured_rows": 6,
        "cache_somatic_rows": 3,
    }

    outside = differences["outside_approved_somatic"]
    assert outside["rows"] == 4
    assert outside["patients"] == 4
    assert outside["keys"] == [
        {"sample_id": "S2B", "key": ["chr1", 300, "G", "A"]},
        {"sample_id": "S4", "key": ["chr2", 200, "T", "A"]},
        {"sample_id": "S5", "key": ["chr3", 100, "C", "G"]},
        {"sample_id": "S7", "key": ["chr4", 200, "A", "C"]},
    ]

    no_cache = differences["measured_no_cache_somatic"]
    assert no_cache["rows"] == 3
    assert no_cache["patients"] == 3
    assert no_cache["keys"] == [
        {"sample_id": "S2B", "key": ["chr1", 300, "G", "A"]},
        {"sample_id": "S5", "key": ["chr3", 100, "C", "G"]},
        {"sample_id": "S7", "key": ["chr4", 200, "A", "C"]},
    ]

    assert differences["approved_vs_cache_label"] == {
        "Germline|Germline": 1,
        "Reference|Reference": 1,
        "Reference|null": 1,
        "Somatic|Somatic": 3,
    }


def test_scope_is_signed_as_no_training_and_no_label_mutation(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json")
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["scope"]["training_authorized"] is False
    assert report["scope"]["label_mutated"] is False
    assert report["scope"]["exploratory_only"] is True


@pytest.mark.parametrize("mutation,message", [
    ("missing_approved", "approved_label"),
    ("bad_contig", "chr"),
    ("duplicate_key", "duplicate"),
    ("conflicting_patient", "patient"),
    ("conflicting_pool", "pool"),
    ("cache_label_with_unmeasured_cache", "cache label"),
    ("raw_labels_with_unmeasured_raw", "raw"),
    ("duplicate_raw_label", "raw"),
    ("bad_raw_label", "raw"),
    ("patient_in_both_pools", "patient"),
    ("bad_pool", "pool"),
    ("bad_reference", "GRCh38"),
])
def test_invalid_ledgers_are_rejected(tmp_path, mutation, message):
    rows = [list(row) for row in ROWS]
    reference = "GRCh38"
    if mutation == "missing_approved":
        payload = json.loads(write_ledger(tmp_path / "ledger.json").read_text())
        del payload["rows"][0]["approved_label"]
        path = tmp_path / "ledger.json"
        path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n",
                        encoding="utf-8")
        rows = None
    elif mutation == "bad_contig":
        rows[0][2] = ("1", 100, "A", "G")
    elif mutation == "duplicate_key":
        rows[1][0] = rows[0][0]
        rows[1][2] = rows[0][2]
    elif mutation == "conflicting_patient":
        rows[1][0] = rows[0][0]
        rows[1][1] = "P9"
    elif mutation == "conflicting_pool":
        rows[1][0] = rows[0][0]
        rows[1][3] = "held"
    elif mutation == "cache_label_with_unmeasured_cache":
        rows[4][5] = "unmeasured"
        rows[4][6] = "Somatic"
    elif mutation == "raw_labels_with_unmeasured_raw":
        rows[4][8] = ["Somatic"]
    elif mutation == "duplicate_raw_label":
        rows[0][8] = ["Somatic", "Somatic"]
    elif mutation == "bad_raw_label":
        rows[0][8] = ["(none)"]
    elif mutation == "patient_in_both_pools":
        rows[0][3] = "held"
    elif mutation == "bad_pool":
        rows[0][3] = "validation"
    elif mutation == "bad_reference":
        reference = "GRCh37"

    if rows is None:
        ledger = tmp_path / "ledger.json"
    else:
        ledger = write_ledger(tmp_path / "ledger.json", rows, reference=reference)
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2, result.stdout
    assert message in result.stderr
    assert not (tmp_path / "out" / "report.json").exists()


def test_ledger_checksum_mismatch_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json")
    result = invoke(tmp_path, ledger, ledger_sha="0" * 64)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr
    assert not (tmp_path / "out" / "report.json").exists()


def test_output_directory_must_be_fresh(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json")
    outdir = tmp_path / "out"
    outdir.mkdir()
    result = invoke(tmp_path, ledger, outdir=outdir)
    assert result.returncode == 2
    assert "fresh" in result.stderr
    assert not (outdir / "report.json").exists()

def test_joint_outcome_distinguishes_raw_labels_from_absence(tmp_path):
    first = list(ROWS[0])
    second = list(ROWS[1])
    second[8] = []
    third = list(ROWS[1])
    third[0] = "S9"
    third[8] = ["Reference"]
    ledger = write_ledger(tmp_path / "ledger.json", [first, second, third])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    joint = load_report(tmp_path)["pools"]["train"]["joint_outcomes"]
    assert {key.rsplit("=", 1)[1]: counts["rows"] for key, counts in joint.items()} == {
        "measured:Somatic": 1,
        "measured:Reference": 1,
        "measured:(none)": 1,
    }
