"""Exercise the omitted workflow ALT2 control matching audit at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_omitted_alt2_controls.py")
HELPER = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_alt2_cohort_low_support.py")

TUMOR = {"tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
         "normal_depth": 30, "normal_alt": 0}


def anchor(sample_id, patient_id, key, **counts):
    row = {"sample_id": sample_id, "patient_id": patient_id, "key": list(key),
           **TUMOR}
    row.update(counts)
    return row


def control(sample_id, patient_id, key, **overrides):
    row = {"sample_id": sample_id, "patient_id": patient_id, "key": list(key),
           "workflow_filter": "NoConsensus", "ds_filter": "RefCall",
           "approved_label": None, "conflict": False, **TUMOR}
    row.update(overrides)
    return row


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_ledger(path, anchors, controls, *, reference="GRCh38", reserved=("R9",)):
    payload = {"reference": reference, "reserved_patients": list(reserved),
               "anchors": anchors, "controls": controls}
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


@pytest.fixture
def ledger(tmp_path):
    return write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G")),
         anchor("S1", "P1", ("chr2", 200, "A", "G")),
         anchor("S2", "P2", ("chr3", 100, "C", "T"))],
        [control("S1", "P1", ("chr2", 300, "A", "G")),
         control("S1", "P1", ("chr2", 400, "A", "G")),
         control("S2", "P2", ("chr3", 300, "C", "T"))])


def test_report_publishes_scope_provenance_and_binding(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_alt2_omitted_control_matches.v1"
    assert report["reference"] == "GRCh38"
    assert "omitted workflow ALT2" in report["scope"]
    assert report["inputs"]["ledger"]["sha256"] == digest(ledger)
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["provenance"]["shared_helper_sha256"] == digest(HELPER)
    assert report["provenance"]["reserved_patients_excluded"] == ["R9"]
    assert report["provenance"]["existing_matched_pairs_outside_frame"] is True
    assert report["exploratory_only"] is True
    assert report["training_authorized"] is False
    assert report["label_mutated"] is False


def test_matches_carry_the_published_shape(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    pairs = report["matches"]
    assert len(pairs) == 3
    for pair in pairs:
        assert set(pair) == {"sample_id", "patient_id", "somatic_key", "reference_key",
                             "somatic_depth", "reference_depth"}
    by_anchor = {tuple(pair["somatic_key"]): pair for pair in pairs}
    assert by_anchor[("chr2", 100, "A", "G")]["reference_key"] == ["chr2", 300, "A", "G"]
    assert by_anchor[("chr2", 100, "A", "G")]["somatic_depth"] == 30
    assert by_anchor[("chr2", 100, "A", "G")]["reference_depth"] == 30
    assert by_anchor[("chr2", 200, "A", "G")]["reference_key"] == ["chr2", 400, "A", "G"]


def test_missing_measurements_are_rejected(tmp_path):
    broken = anchor("S1", "P1", ("chr2", 100, "A", "G"))
    del broken["normal_depth"]
    ledger = write_ledger(tmp_path / "ledger.json", [broken], [])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "missing measurement fields" in result.stderr


def test_alias_isolation_keeps_pairs_inside_one_alias(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S2", "P2", ("chr2", 300, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["matches"] == []
    assert report["totals"]["eligible_unmatched_controls"] == 1
    assert report["unmatched_anchors"][0]["somatic_key"] == ["chr2", 100, "A", "G"]


def test_inconsistent_patient_alias_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G")),
         anchor("S1", "P9", ("chr2", 200, "A", "G"))],
        [])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "inconsistent patient alias" in result.stderr


def test_reserved_donor_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "R9", ("chr2", 100, "A", "G"))], [], reserved=("R9",))
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "reserved patient identity" in result.stderr


def test_duplicate_sample_allele_key_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S1", "P1", ("chr2", 100, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "duplicate sample-allele key" in result.stderr


def test_ineligible_anchor_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"), normal_alt=1)], [])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "not strictly eligible" in result.stderr


def test_multiple_depth_strata_are_matched_separately(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"), tumor_depth=10),
         anchor("S1", "P1", ("chr2", 200, "A", "G"), tumor_depth=25),
         anchor("S1", "P1", ("chr2", 300, "A", "G"), tumor_depth=50)],
        [control("S1", "P1", ("chr2", 400, "A", "G"), tumor_depth=11),
         control("S1", "P1", ("chr2", 500, "A", "G"), tumor_depth=26),
         control("S1", "P1", ("chr2", 600, "A", "G"), tumor_depth=55)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    by_anchor = {tuple(pair["somatic_key"]): pair for pair in report["matches"]}
    assert len(by_anchor) == 3
    assert by_anchor[("chr2", 100, "A", "G")]["reference_key"] == ["chr2", 400, "A", "G"]
    assert by_anchor[("chr2", 200, "A", "G")]["reference_key"] == ["chr2", 500, "A", "G"]
    assert by_anchor[("chr2", 300, "A", "G")]["reference_key"] == ["chr2", 600, "A", "G"]


def test_maximum_cardinality_in_one_group(tmp_path):
    anchors = [anchor("S1", "P1", ("chr2", 100 + index, "A", "G")) for index in range(3)]
    controls = [control("S1", "P1", ("chr2", 300 + index, "A", "G")) for index in range(2)]
    ledger = write_ledger(tmp_path / "ledger.json", anchors, controls)
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["totals"]["matches"] == 2
    assert report["totals"]["unmatched_anchors"] == 1
    assert report["eligible_unmatched_controls"] == []


def test_control_rejection_reasons_are_reported(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S1", "P1", ("chr2", 300, "A", "G"), ds_filter="Variant"),
         control("S1", "P1", ("chr2", 400, "A", "G"), workflow_filter="Somatic"),
         control("S1", "P1", ("chr2", 500, "A", "G"), approved_label="Somatic"),
         control("S1", "P1", ("chr2", 600, "A", "G"), conflict=True),
         control("S1", "P1", ("chr2", 700, "A", "G"), tumor_alt=3),
         control("S1", "P1", ("chr2", 800, "A", "G"), tumor_alt_templates=1),
         control("S1", "P1", ("chr2", 900, "A", "G"), tumor_depth=1, tumor_alt=1),
         control("S1", "P1", ("chr2", 1000, "A", "G"), normal_depth=10),
         control("S1", "P1", ("chr2", 1100, "A", "G"), normal_alt=1),
         control("S1", "P1", ("chr2", 1200, "A", "G"), normal_depth=None, normal_alt=None)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    counts = report["control_rejections"]["counts"]
    assert counts["ds_filter_not_refcall"] == 1
    assert counts["workflow_not_noconsensus"] == 1
    assert counts["approved_label_present"] == 1
    assert counts["competing_evidence"] == 1
    assert counts["tumor_alt_not_two"] == 1
    assert counts["insufficient_templates"] == 1
    assert counts["tumor_depth_below_two"] == 1
    assert counts["normal_depth_below_20"] == 1
    assert counts["normal_alt_observed"] == 1
    assert counts["normal_evidence_missing"] == 1
    assert report["totals"]["rejected_controls"] == 10
    assert report["totals"]["matches"] == 0


def test_zero_control_report_is_valid(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))], [])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    assert report["totals"]["controls"] == 0
    assert report["totals"]["matches"] == 0
    assert report["totals"]["unmatched_anchors"] == 1
    assert report["aliases"]["S1"]["anchors"] == 1
    assert report["donors"]["P1"]["unmatched_anchors"] == 1


def test_zero_depth_zero_alt_pair_is_measured_and_ineligible(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S1", "P1", ("chr2", 300, "A", "G"), tumor_depth=0, tumor_alt=0),
         control("S1", "P1", ("chr2", 400, "A", "G"), normal_depth=0, normal_alt=0)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    counts = report["control_rejections"]["counts"]
    assert counts["tumor_depth_below_two"] == 1
    assert counts["normal_depth_below_20"] == 1
    assert counts["tumor_evidence_missing"] == 0
    assert counts["normal_evidence_missing"] == 0
    assert report["totals"]["rejected_controls"] == 2
    assert report["totals"]["eligible_controls"] == 0
    assert report["totals"]["matches"] == 0


def test_boolean_depth_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S1", "P1", ("chr2", 300, "A", "G"), tumor_depth=False, tumor_alt=0)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "positive integer tumor_depth" in result.stderr


def test_empty_workflow_filter_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S1", "P1", ("chr2", 300, "A", "G"), workflow_filter="")])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "nonempty string workflow_filter" in result.stderr


def test_nonstring_ds_filter_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S1", "P1", ("chr2", 300, "A", "G"), ds_filter=7)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "nonempty string ds_filter" in result.stderr


def test_missing_templates_get_their_own_rejection_reason(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [anchor("S1", "P1", ("chr2", 100, "A", "G"))],
        [control("S1", "P1", ("chr2", 300, "A", "G"), tumor_alt_templates=None)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    counts = report["control_rejections"]["counts"]
    assert counts["tumor_alt_templates_missing"] == 1
    assert counts["insufficient_templates"] == 0
    assert report["control_rejections"]["rows"][0]["reason"] == "tumor_alt_templates_missing"


def test_checksum_mismatch_is_refused(tmp_path, ledger):
    result = invoke(tmp_path, ledger, sha="0" * 64)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr
    assert not (tmp_path / "out").exists()


def test_existing_output_directory_is_refused(tmp_path, ledger):
    outdir = tmp_path / "out"
    outdir.mkdir()
    result = invoke(tmp_path, ledger, outdir=outdir)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr
