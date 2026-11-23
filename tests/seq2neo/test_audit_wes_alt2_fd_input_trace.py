"""Exercise the FD model input trace audit at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_alt2_fd_input_trace.py")
MODES = ("dna", "dna_rna")

# (case key, control key, raw ALT band, case depth, control depth)
PAIRS = [
    (("chr1", 100, "A", "G"), ("chr1", 200, "A", "G"), "le2", 30, 30),
    (("chr1", 300, "A", "G"), ("chr1", 400, "A", "G"), "ge3", 40, 40),
]

# key -> mode -> (bam, selected, encoded, model_input, complete_identity)
OBSERVATIONS = {
    ("chr1", 100, "A", "G"): {
        "dna": (3, 2, 2, 2, True),
        "dna_rna": (3, 3, 3, 1, True),
    },
    ("chr1", 200, "A", "G"): {
        "dna": (3, 3, 3, 3, True),
        "dna_rna": (3, 3, 3, 3, True),
    },
    ("chr1", 300, "A", "G"): {
        "dna": (2, 2, 1, 1, True),
        "dna_rna": (2, 2, 2, 2, False),
    },
    ("chr1", 400, "A", "G"): {
        "dna": (1, 1, 1, 1, True),
        "dna_rna": (1, 1, 1, 1, True),
    },
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_frame(path, pairs=None, *, reference="GRCh38"):
    pairs = PAIRS if pairs is None else pairs
    payload = {
        "reference": reference,
        "pairs": [
            {
                "case": list(case),
                "control": list(control),
                "raw_alt_band": band,
                "case_bam_depth": case_depth,
                "control_bam_depth": control_depth,
                "unrelated_field": "ignored",
            }
            for case, control, band, case_depth, control_depth in pairs
        ],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def write_observations(path, observations=None, *, reference="GRCh38"):
    observations = OBSERVATIONS if observations is None else observations
    rows = []
    for key in sorted(observations):
        for mode in MODES:
            bam, selected, encoded, model_input, complete = observations[key][mode]
            rows.append({
                "key": list(key),
                "mode": mode,
                "bam_alt_templates": bam,
                "selected_alt_templates": selected,
                "encoded_alt_templates": encoded,
                "model_input_alt_templates": model_input,
                "complete_identity": complete,
                "unrelated_field": "ignored",
            })
    payload = {"reference": reference, "rows": rows}
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def inputs(tmp_path):
    return write_frame(tmp_path / "frame.json"), write_observations(tmp_path / "observations.json")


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


def state_of(report, mode, role, key):
    for observation in report["modes"][mode]["observations"]:
        if observation["role"] == role and observation["key"] == list(key):
            return observation["state"]
    raise AssertionError(f"no observation for {mode} {role} {key}")


def test_report_describes_modes_roles_states_and_exact_keys(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_alt2_fd_input_trace.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["frame"]["sha256"] == digest(inputs[0])
    assert report["inputs"]["observations"]["sha256"] == digest(inputs[1])
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["policy"]["states"] == ["unresolved", "selection_loss", "encoding_loss",
                                          "collation_loss", "preserved"]

    dna = report["modes"]["dna"]
    assert dna["case"]["rows"] == 2
    assert dna["control"]["rows"] == 2
    assert dna["case"]["states"] == {
        "unresolved": 0,
        "selection_loss": 1,
        "encoding_loss": 1,
        "collation_loss": 0,
        "preserved": 0,
    }
    assert dna["control"]["states"] == {
        "unresolved": 1,
        "selection_loss": 0,
        "encoding_loss": 0,
        "collation_loss": 0,
        "preserved": 1,
    }

    rna = report["modes"]["dna_rna"]
    assert rna["case"]["states"]["collation_loss"] == 1
    assert rna["case"]["states"]["unresolved"] == 1
    assert rna["control"]["states"]["preserved"] == 1
    assert rna["control"]["states"]["unresolved"] == 1

    assert state_of(report, "dna", "case", ("chr1", 100, "A", "G")) == "selection_loss"
    assert state_of(report, "dna", "case", ("chr1", 300, "A", "G")) == "encoding_loss"
    assert state_of(report, "dna", "control", ("chr1", 200, "A", "G")) == "preserved"
    assert state_of(report, "dna", "control", ("chr1", 400, "A", "G")) == "unresolved"
    assert state_of(report, "dna_rna", "case", ("chr1", 100, "A", "G")) == "collation_loss"
    assert state_of(report, "dna_rna", "case", ("chr1", 300, "A", "G")) == "unresolved"
    assert state_of(report, "dna_rna", "control", ("chr1", 400, "A", "G")) == "unresolved"


def test_observation_rows_carry_exact_counts_and_losses(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    rows = {(tuple(row["key"]), row["mode"]): row
            for row in report["modes"]["dna"]["observations"]}
    row = rows[(("chr1", 100, "A", "G"), "dna")]
    assert row["bam_alt_templates"] == 3
    assert row["selected_alt_templates"] == 2
    assert row["encoded_alt_templates"] == 2
    assert row["model_input_alt_templates"] == 2
    assert row["complete_identity"] is True
    assert row["first_loss_step"] == "selection"
    assert row["losses"] == [{"step": "selection", "from": 3, "to": 2}]


def test_additional_decreases_are_reported_after_the_first_loss(tmp_path, inputs):
    observations = {key: {mode: list(values) for mode, values in modes.items()}
                    for key, modes in OBSERVATIONS.items()
                    if key in {("chr1", 100, "A", "G"), ("chr1", 200, "A", "G")}}
    observations[("chr1", 100, "A", "G")]["dna"] = [4, 3, 2, 1, True]
    observations[("chr1", 100, "A", "G")]["dna_rna"] = [4, 3, 2, 1, True]
    frame = write_frame(inputs[0], pairs=[(("chr1", 100, "A", "G"), ("chr1", 200, "A", "G"),
                                           "le2", 30, 30)])
    observations_path = write_observations(inputs[1], observations)
    result = invoke(tmp_path, (frame, observations_path))
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    row = {(tuple(item["key"]), item["mode"]): item
           for item in report["modes"]["dna"]["observations"]}[(("chr1", 100, "A", "G"), "dna")]
    assert row["state"] == "selection_loss"
    assert row["first_loss_step"] == "selection"
    assert row["losses"] == [
        {"step": "selection", "from": 4, "to": 3},
        {"step": "encoding", "from": 3, "to": 2},
        {"step": "collation", "from": 2, "to": 1},
    ]


def test_single_template_baseline_is_unresolved(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    row = {(tuple(item["key"]), item["mode"]): item
           for item in report["modes"]["dna"]["observations"]}[(("chr1", 400, "A", "G"), "dna")]
    assert row["state"] == "unresolved"
    assert row["first_loss_step"] is None
    assert row["losses"] == []


def test_incomplete_identity_is_unresolved_even_with_losses(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    row = {(tuple(item["key"]), item["mode"]): item
           for item in report["modes"]["dna_rna"]["observations"]}[(("chr1", 300, "A", "G"),
                                                                   "dna_rna")]
    assert row["state"] == "unresolved"


def test_counts_are_reported_per_mode_and_role(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["modes"]["dna"]["case"]["rows"] == 2
    assert report["modes"]["dna_rna"]["control"]["rows"] == 2
    assert report["totals"]["pairs"] == 2
    assert report["frame"]["bands"] == {"le2": 1, "ge3": 1}
    assert report["frame"]["case_rows"] == 2
    assert report["frame"]["control_rows"] == 2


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


def test_repeated_pair_member_is_rejected(tmp_path, inputs):
    write_frame(inputs[0], pairs=[(("chr1", 100, "A", "G"), ("chr1", 100, "A", "G"),
                                   "le2", 30, 30)])
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "repeated pair member" in result.stderr


def test_duplicate_pair_member_is_rejected(tmp_path, inputs):
    write_frame(inputs[0], pairs=[(("chr1", 100, "A", "G"), ("chr1", 200, "A", "G"),
                                   "le2", 30, 30),
                                  (("chr1", 100, "A", "G"), ("chr1", 300, "A", "G"),
                                   "ge3", 40, 40)])
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "duplicate" in result.stderr


def test_mixed_match_roles_are_rejected(tmp_path, inputs):
    write_frame(inputs[0], pairs=[(("chr1", 100, "A", "G"), ("chr1", 200, "A", "G"),
                                   "le2", 30, 30),
                                  (("chr1", 300, "A", "G"), ("chr1", 100, "A", "G"),
                                   "ge3", 40, 40)])
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "match role" in result.stderr


def test_missing_mode_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"] = [row for row in payload["rows"]
                       if not (row["key"] == ["chr1", 100, "A", "G"] and row["mode"] == "dna_rna")]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "missing" in result.stderr


def test_extra_mode_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"].append({"key": ["chr1", 999, "A", "G"], "mode": "dna",
                             "bam_alt_templates": 2, "selected_alt_templates": 2,
                             "encoded_alt_templates": 2, "model_input_alt_templates": 2,
                             "complete_identity": True})
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "outside" in result.stderr


def test_duplicate_mode_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"].append(dict(payload["rows"][0]))
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "duplicate" in result.stderr


def test_impossible_counts_are_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["selected_alt_templates"] = 9
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "cannot exceed" in result.stderr


def test_count_above_matched_depth_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["bam_alt_templates"] = 31
    payload["rows"][1]["bam_alt_templates"] = 31
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "depth" in result.stderr


def test_non_boolean_completeness_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["complete_identity"] = "yes"
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "complete_identity" in result.stderr


def test_inconsistent_bam_counts_across_modes_are_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    for row in payload["rows"]:
        if row["key"] == ["chr1", 100, "A", "G"] and row["mode"] == "dna_rna":
            row["bam_alt_templates"] = 5
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "BAM" in result.stderr


def test_invalid_allele_key_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["key"] = ["chr1", "100", "A", "G"]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "invalid canonical SNV" in result.stderr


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
    report = load_report(tmp_path)
    assert report["study"].startswith("same-donor mechanistic trace")



def test_report_preserves_exact_pairs_when_case_and_control_orders_differ(tmp_path, inputs):
    frame, observations = inputs
    a, b = PAIRS
    write_frame(frame, [(a[0], b[1], a[2], a[3], b[4]), (b[0], a[1], b[2], b[3], a[4])])
    result = invoke(tmp_path, (frame, observations))
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    assert report["modes"]["dna"]["pairs"] == [
        {"case": list(a[0]), "control": list(b[1]), "raw_alt_band": "le2",
         "case_bam_depth": 30, "control_bam_depth": 40,
         "case_state": "selection_loss", "control_state": "unresolved"},
        {"case": list(b[0]), "control": list(a[1]), "raw_alt_band": "ge3",
         "case_bam_depth": 40, "control_bam_depth": 30,
         "case_state": "encoding_loss", "control_state": "preserved"},
    ]


def test_duplicate_identity_fields_are_rejected(tmp_path, inputs):
    _, observations = inputs
    payload = observations.read_text()
    observations.write_text(payload.replace('"complete_identity": true',
                                            '"complete_identity": false, "complete_identity": true', 1))
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "duplicate JSON field 'complete_identity'" in result.stderr
