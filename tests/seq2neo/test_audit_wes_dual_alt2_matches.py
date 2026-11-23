"""Exercise the expanded dual-ALT2 matching audit at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_dual_alt2_matches.py")

# (sample_id, patient_id, key, label, discovery_band, counts, nominations)
ROWS = [
    ("S1", "P1", ("chr2", 100, "A", "G"), "Somatic", "prior_low_vaf",
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 30, "normal_alt": 0},
     [("chr2", 300, "A", "G"), ("chr2", 400, "A", "G")]),
    ("S1", "P1", ("chr2", 200, "A", "G"), "Somatic", "expanded",
     {"tumor_depth": 31, "tumor_alt": 2, "tumor_alt_templates": 3,
      "normal_depth": 30, "normal_alt": 0},
     [("chr2", 300, "A", "G")]),
    ("S1", "P1", ("chr2", 300, "A", "G"), "Reference", None,
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 30, "normal_alt": 0}, []),
    ("S1", "P1", ("chr2", 400, "A", "G"), "Reference", None,
     {"tumor_depth": 29, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 30, "normal_alt": 0}, []),
    ("S2", "P2", ("chr3", 100, "C", "T"), "Somatic", "expanded",
     {"tumor_depth": 10, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 30, "normal_alt": 0},
     [("chr3", 300, "C", "T")]),
    ("S2", "P2", ("chr3", 200, "C", "T"), "Somatic", "prior_low_vaf",
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 30, "normal_alt": 1}, []),
    ("S2", "P2", ("chr3", 300, "C", "T"), "Reference", None,
     {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 30, "normal_alt": 0}, []),
    ("S2", "P2", ("chr3", 400, "C", "T"), "Reference", None,
     {"tumor_depth": 30, "tumor_alt": 3, "tumor_alt_templates": 3,
      "normal_depth": 30, "normal_alt": 0}, []),
    ("S3", "P3", ("chr4", 100, "G", "A"), "Somatic", "expanded",
     {"tumor_depth": 45, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 40, "normal_alt": 0},
     [("chr4", 300, "G", "A")]),
    ("S3", "P3", ("chr4", 300, "G", "A"), "Reference", None,
     {"tumor_depth": 45, "tumor_alt": 2, "tumor_alt_templates": 2,
      "normal_depth": 40, "normal_alt": 0}, []),
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frame_rows(rows=None):
    return [{"sample_id": sample_id, "patient_id": patient_id, "key": list(key),
             "label": label, "precap_alt": 2, "discovery_band": band,
             "unrelated_field": "ignored"}
            for sample_id, patient_id, key, label, band, _, _ in
            (ROWS if rows is None else rows)]


def observation_rows(rows=None):
    payload = []
    for sample_id, _, key, label, _, counts, nominations in (ROWS if rows is None else rows):
        row = {"sample_id": sample_id, "key": list(key), **counts}
        if label == "Somatic":
            row["nominated_reference_keys"] = [list(nominated) for nominated in nominations]
        payload.append(row)
    return payload


def write_frame(path, rows=None, *, reference="GRCh38", reserved=("R9",)):
    payload = {"reference": reference, "reserved_patients": list(reserved),
               "rows": frame_rows(rows)}
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def write_observations(path, rows=None, *, reference="GRCh38"):
    payload = {"reference": reference, "rows": observation_rows(rows)}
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


def test_report_publishes_scope_provenance_and_bindings(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_alt2_dual_alt2_matches.v1"
    assert report["reference"] == "GRCh38"
    assert "expanded dual-ALT2" in report["scope"]
    assert report["inputs"]["frame"]["sha256"] == digest(inputs[0])
    assert report["inputs"]["observations"]["sha256"] == digest(inputs[1])
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["provenance"]["labels_preserved"] is True
    assert report["provenance"]["official_hold_preserved"] is True
    assert report["provenance"]["reserved_patients_excluded"] == ["R9"]
    assert report["training_authorized"] is False
    assert report["label_mutated"] is False


def test_pairs_carry_the_published_shape(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    pair = next(item for item in report["pairs"]
                if item["somatic_key"] == ["chr4", 100, "G", "A"])
    assert set(pair) == {"sample_id", "patient_id", "somatic_key", "reference_key",
                         "somatic_depth", "reference_depth", "discovery_band"}
    assert pair["sample_id"] == "S3"
    assert pair["patient_id"] == "P3"
    assert pair["reference_key"] == ["chr4", 300, "G", "A"]
    assert pair["somatic_depth"] == 45
    assert pair["reference_depth"] == 45
    assert pair["discovery_band"] == "expanded"


def test_matching_reaches_maximum_cardinality_where_greedy_fails(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    sample_one = [pair for pair in report["pairs"] if pair["sample_id"] == "S1"]
    assert len(sample_one) == 2
    matched = {tuple(pair["somatic_key"]): tuple(pair["reference_key"])
               for pair in sample_one}
    assert matched[(("chr2", 100, "A", "G"))] == ("chr2", 400, "A", "G")
    assert matched[(("chr2", 200, "A", "G"))] == ("chr2", 300, "A", "G")
    assert report["totals"]["pairs"] == 3


def test_unmatched_eligible_positives_are_reported(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    unmatched = report["unmatched_positives"]
    assert [(item["sample_id"], item["key"]) for item in unmatched] == [
        ("S2", ["chr3", 100, "C", "T"])]
    assert unmatched[0]["patient_id"] == "P2"
    assert unmatched[0]["discovery_band"] == "expanded"
    assert report["totals"]["unmatched_positives"] == 1


def test_ineligible_somatic_rows_are_not_matched_or_listed(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert all(pair["somatic_key"] != ["chr3", 200, "C", "T"] for pair in report["pairs"])
    assert all(item["key"] != ["chr3", 200, "C", "T"]
               for item in report["unmatched_positives"])
    assert report["states"]["normal_alt_observed"] == 1


def test_reference_rows_need_exact_native_support_two(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert all(pair["reference_key"] != ["chr3", 400, "C", "T"] for pair in report["pairs"])
    assert report["eligibility"]["reference_candidate_rows"] == 4


def test_depth_band_separation_blocks_a_cross_band_edge(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert all(pair["sample_id"] != "S2" for pair in report["pairs"])
    assert report["policy"]["depth_bands"] == {
        "below_20": "corrected tumor depth below 20",
        "20_to_39": "corrected tumor depth 20 to 39",
        "40_plus": "corrected tumor depth 40 or more",
    }


def test_labels_and_eligibility_counts_are_published(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["labels"]["Somatic"] == {"rows": 5, "patients": 3, "eligible_rows": 4,
                                           "eligible_patients": 3, "candidate_rows": 0}
    assert report["labels"]["Reference"] == {"rows": 5, "patients": 3, "eligible_rows": 4,
                                             "eligible_patients": 3, "candidate_rows": 4}
    assert report["eligibility"]["eligible_somatic_rows"] == 4
    assert report["eligibility"]["eligible_somatic_patients"] == 3
    assert report["eligibility"]["ineligible_somatic_rows"] == 1
    assert report["totals"] == {"rows": 10, "patients": 3, "samples": 3, "pairs": 3,
                                "unmatched_positives": 1}


def test_patient_counts_are_published(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert set(report["patients"]) == {"P1", "P2", "P3"}
    assert report["patients"]["P1"] == {"somatic_rows": 2, "reference_rows": 2,
                                        "eligible_somatic_rows": 2, "matched_pairs": 2}
    assert report["patients"]["P2"]["matched_pairs"] == 0


def test_novel_and_previous_positive_split_is_published(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["discovery_bands"]["expanded"] == {
        "rows": 3, "patients": 3, "eligible_rows": 3, "matched_pairs": 2,
        "unmatched_positives": 1}
    assert report["discovery_bands"]["prior_low_vaf"] == {
        "rows": 2, "patients": 2, "eligible_rows": 1, "matched_pairs": 1,
        "unmatched_positives": 0}


def test_run_is_deterministic(tmp_path, inputs):
    first = invoke(tmp_path, inputs, outdir=tmp_path / "out-a")
    second = invoke(tmp_path, inputs, outdir=tmp_path / "out-b")
    assert first.returncode == 0, first.stderr
    assert second.returncode == 0, second.stderr
    assert (tmp_path / "out-a/report.json").read_bytes() == (
        tmp_path / "out-b/report.json").read_bytes()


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


def test_reserved_alias_overlap_is_rejected(tmp_path, inputs):
    write_frame(inputs[0], reserved=("P1",))
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "reserved" in result.stderr


def test_duplicate_frame_key_is_rejected(tmp_path, inputs):
    rows = list(ROWS) + [ROWS[0]]
    write_frame(inputs[0], rows)
    write_observations(inputs[1], rows)
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "duplicate" in result.stderr


def test_conflicting_sample_to_patient_mapping_is_rejected(tmp_path, inputs):
    rows = list(ROWS) + [("S1", "P9", ("chr2", 900, "A", "G"), "Somatic", "expanded",
                           {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
                            "normal_depth": 30, "normal_alt": 0}, [])]
    write_frame(inputs[0], rows)
    write_observations(inputs[1], rows)
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "sample identity" in result.stderr


def test_held_chromosome_rows_are_rejected(tmp_path, inputs):
    rows = list(ROWS) + [("S9", "P9", ("chr21", 100, "A", "G"), "Somatic", "expanded",
                           {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
                            "normal_depth": 30, "normal_alt": 0}, [])]
    write_frame(inputs[0], rows)
    write_observations(inputs[1], rows)
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "held chromosome" in result.stderr


def test_missing_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"] = [row for row in payload["rows"]
                       if row["key"] != ["chr2", 100, "A", "G"]]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "missing" in result.stderr


def test_extra_observation_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"].append({"sample_id": "S1", "key": ["chr2", 999, "A", "G"],
                            "tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
                            "normal_depth": 30, "normal_alt": 0,
                            "nominated_reference_keys": []})
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "extra" in result.stderr


def test_input_feature_mismatch_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[0].read_text())
    payload["rows"][0]["precap_alt"] = 3
    inputs[0].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "feature mismatch" in result.stderr


def test_observation_frame_feature_disagreement_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["precap_alt"] = 1
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "feature mismatch" in result.stderr


def test_somatic_label_requires_a_discovery_band(tmp_path, inputs):
    payload = json.loads(inputs[0].read_text())
    payload["rows"][0]["discovery_band"] = None
    inputs[0].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "discovery band" in result.stderr


def test_reference_label_requires_a_null_discovery_band(tmp_path, inputs):
    payload = json.loads(inputs[0].read_text())
    payload["rows"][2]["discovery_band"] = "expanded"
    inputs[0].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "null discovery band" in result.stderr


def test_somatic_observation_requires_nominations(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0].pop("nominated_reference_keys")
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "nominated_reference_keys" in result.stderr


def test_reference_observation_must_omit_nominations(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][2]["nominated_reference_keys"] = []
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "unexpected nominated_reference_keys" in result.stderr


def test_nomination_outside_the_frame_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["nominated_reference_keys"] = [["chr2", 777, "A", "G"]]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "outside the frame" in result.stderr


def test_nomination_of_a_somatic_row_is_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["nominated_reference_keys"] = [["chr2", 200, "A", "G"]]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "not a Reference frame row" in result.stderr


def test_more_than_eight_nominations_are_rejected(tmp_path, inputs):
    payload = json.loads(inputs[1].read_text())
    payload["rows"][0]["nominated_reference_keys"] = [
        ["chr2", 300, "A", "G"], ["chr2", 400, "A", "G"], ["chr2", 500, "A", "G"],
        ["chr2", 600, "A", "G"], ["chr2", 700, "A", "G"], ["chr2", 800, "A", "G"],
        ["chr2", 810, "A", "G"], ["chr2", 820, "A", "G"], ["chr2", 830, "A", "G"]]
    inputs[1].write_text(json.dumps(payload), encoding="utf-8")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "at most 8" in result.stderr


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


@pytest.mark.parametrize("updates", [
    {"normal_depth": None, "normal_alt": None},
    {"normal_depth": 19},
    {"normal_alt": 1},
    {"tumor_alt_templates": 1},
])
def test_reference_must_meet_the_same_native_evidence_guard(tmp_path, inputs, updates):
    frame, observations = inputs
    packet = json.loads(observations.read_text())
    for row in packet["rows"]:
        if row["key"] == ["chr2", 300, "A", "G"]:
            row.update(updates)
    observations.write_text(json.dumps(packet))
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["labels"]["Reference"]["eligible_rows"] == 3
    assert all(pair["reference_key"] != ["chr2", 300, "A", "G"] for pair in report["pairs"])


def test_rejects_bare_held_chromosome_alias(tmp_path, inputs):
    frame, observations = inputs
    packet = json.loads(frame.read_text())
    packet["rows"][0]["key"][0] = "21"
    frame.write_text(json.dumps(packet))
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "chr-prefixed" in result.stderr


def test_long_augmenting_path_has_no_python_recursion_limit(tmp_path):
    size = 1100
    refs = [("chr2", 10000 + index, "A", "T") for index in range(size)]
    counts = {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
              "normal_depth": 30, "normal_alt": 0}
    # Every initial vertex prefers its previous slot. The final vertex reaches
    # the free slot only by redistributing a chain of earlier assignments.
    reference_rows = [("sample", "patient", key, "Reference", None, counts, []) for key in refs]
    positives = [("sample", "patient", ("chr2", index + 1, "C", "T"), "Somatic", "expanded",
                  counts, [refs[index], refs[index + 1]]) for index in range(size - 1)]
    positives.append(("sample", "patient", ("chr2", size, "C", "T"), "Somatic", "expanded", counts, [refs[0]]))
    rows = positives + reference_rows
    frame = write_frame(tmp_path / "frame.json", rows)
    observations = write_observations(tmp_path / "observations.json", rows)
    result = invoke(tmp_path, (frame, observations))
    assert result.returncode == 0, result.stderr
    assert len(load_report(tmp_path)["pairs"]) == size
