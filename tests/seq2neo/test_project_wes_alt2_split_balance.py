"""Test split-aware P0.2 evidence through the public projection CLI."""

import copy
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/project_wes_alt2_split_balance.py"


def write_json(path, body):
    path.write_text(json.dumps(body))
    return path


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def screen(tmp_path):
    root = tmp_path
    train_ids = ["PRJNA100_101", "PRJNA100_102", "PRJNA100_103", "PRJNA100_104", "PRJNA200_201"]
    held_id = "PRJNA999_900"

    def pool(name, aliases):
        return write_json(root / f"{name}.json", {
            "schema_version": 1, "training_approved": False,
            "samples": [{"sample_pool": name, "sample_id": alias} for alias in aliases],
        })

    identities = root / "patients.tsv"
    with identities.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("sample_id", "project_id", "patient_id"))
        for sample_id, patient in zip((*train_ids, held_id), ("held", "low", "high", "unscreened", "one", "held")):
            writer.writerow((sample_id, sample_id.split("_")[0], patient))

    def band(primary, sensitivity):
        return {"primary": primary, "sensitivity": sensitivity, "excluded_normal": 5,
                "total": primary + sensitivity + 5}

    def sample(band1, band2):
        primary = band1["primary"] + band2["primary"]
        sensitivity = band1["sensitivity"] + band2["sensitivity"]
        return {"EVO_ALT2_5_12": band1, "EVO_ALT2_secondary": band2,
                "sample": {"primary": primary, "sensitivity": sensitivity,
                           "total_if_sensitivity_included": primary + sensitivity}}

    samples = {
        "PRJNA100_101": sample(band(2, 7), band(2, 3)),
        "PRJNA100_102": sample(band(1000, 5), band(500, 5)),
        "PRJNA100_103": sample(band(30000, 20), band(15000, 30)),
        "PRJNA200_201": sample(band(200, 5), band(100, 0)),
    }
    count_report = write_json(root / "screen.json", {
        "schema": "dataset_v3_4_trial.cohort_yield.v1", "samples": samples, "project": {
            "PRJNA100": {"n": 3, "primary": 46504 / 3, "sensitivity": 70 / 3, "total": 46574 / 3},
            "PRJNA200": {"n": 1, "primary": 300, "sensitivity": 5, "total": 305},
        },
    })
    handoff = write_json(root / "handoff.json", {
        "schema": "wes_alt2_handoff_receipt.v1", "state": "hold", "run_class": "pilot",
        "training_approved": False, "reference": {"build": "GRCh38"},
        "selected_rows": {"independent_positives.tsv.gz": 0, "weak_negatives.tsv.gz": 0},
        "reasons": ["evidence_awaiting_review", "admitted_label_shortfall"],
        "planned_negative_visits": None, "planned_optimizer_steps": None,
    })
    output = root / "balance.json"
    inputs = {"screen": count_report, "train-pool": pool("train_pool", train_ids),
              "reserved-pool": pool("reserved", [held_id]), "patient-manifest": identities, "handoff": handoff}
    argv = [sys.executable, str(SCRIPT)]
    for name, path in inputs.items():
        argv.extend((f"--{name}", str(path), f"--{name}-sha256", sha256(path)))
    argv.extend(("--output", str(output)))
    return argv, output, inputs


def test_excludes_cross_project_patient_alias_before_capping_and_projection(screen):
    argv, output, _ = screen
    run = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert run.returncode == 0, run.stderr
    report = json.loads(output.read_text())
    assert report["scope"] == "historical_screen_projection_only"
    assert report["split"]["before"] == {"aliases": 5, "patients": 5}
    assert report["split"]["after"] == {"aliases": 4, "patients": 4}
    assert report["split"]["excluded_aliases"] == ["PRJNA100_101"]
    assert report["observed"]["eligible_aliases"] == ["PRJNA100_102", "PRJNA100_103", "PRJNA200_201"]
    assert report["observed"]["split_safe_sensitivity_rows"] == 65
    scenario = report["scenarios"]["20k/10k"]
    assert scenario["per_alias"]["PRJNA100_103"]["primary_rows"] == 30000
    assert scenario["by_project"]["PRJNA100"]["eligible_screened_aliases"] == 2
    assert scenario["projection"]["primary_rows"] == 47550
    assert scenario["leave_one_out"]["PRJNA100_102"]["primary_rows"] == 90300
    assert scenario["leave_one_out"]["PRJNA200_201"]["missing_projects"] == ["PRJNA200"]
    assert scenario["leave_one_out"]["PRJNA200_201"]["primary_rows"] is None
    exposure = scenario["relative_exposure"]
    assert exposure["no_uplift_share"] == pytest.approx(47550 / 11677329)
    assert exposure["normalized_1_6x_share"] == pytest.approx(76080 / 11705859)
    assert exposure["minimum_factor_for_10pct"] == pytest.approx(11629779 / 427950)
    assert report["handoff"]["state"] == "hold"
    assert report["handoff"]["selected_rows"]["weak_negatives.tsv.gz"] == 0


@pytest.mark.parametrize(("broken", "diagnostic"), [
    ("screen_checksum", "checksum or size mismatch"),
    ("band_sum", "stratum"),
    ("moved_project", "project ownership"),
    ("not_held", "held"),
])
def test_broken_input_cannot_publish_projection(screen, broken, diagnostic):
    argv, output, inputs = screen
    if broken in {"screen_checksum", "band_sum"}:
        flag = "screen"
        doc = json.loads(inputs[flag].read_text())
        doc["samples"]["PRJNA100_103"]["EVO_ALT2_5_12"]["total"] += 1
        write_json(inputs[flag], doc)
    elif broken == "moved_project":
        flag = "patient-manifest"
        path = inputs[flag]
        path.write_text(path.read_text().replace("PRJNA100_103\tPRJNA100", "PRJNA100_103\tPRJNA200"))
    else:
        flag = "handoff"
        doc = copy.copy(json.loads(inputs[flag].read_text()))
        doc["training_approved"] = True
        write_json(inputs[flag], doc)
    if broken != "screen_checksum":
        argv[argv.index(f"--{flag}-sha256") + 1] = sha256(inputs[flag])
    result = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert result.returncode == 2
    assert diagnostic in result.stderr
    assert not output.exists()
