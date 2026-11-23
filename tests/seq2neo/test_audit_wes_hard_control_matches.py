"""Exercise the hard control match CLI at its command boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_hard_control_matches.py")

RESERVED = ("D_reserved",)


def row(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G"), **overrides):
    record = {"sample_id": sample_id, "donor": donor, "key": list(key),
              "tumor_depth": 25, "tumor_alt": 2, "normal_depth": 30, "normal_alt": 0}
    record.update(overrides)
    return record


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_ledger(path, targets, controls=(), *, reference="GRCh38", reserved=RESERVED):
    payload = {"reference": reference, "reserved_donors": list(reserved),
               "targets": list(targets), "controls": list(controls)}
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
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr5", 200, "C", "T"))],
        [row(key=("chr2", 150, "A", "G")),
         row(key=("chr5", 250, "C", "T"))])


def test_report_publishes_scope_binding_and_hashes(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_alt2_hard_control_matches.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["ledger"]["sha256"] == digest(ledger)
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["implementation"]["shared_helper_sha256"]
    assert report["provenance"]["reserved_donors_excluded"] == ["D_reserved"]
    assert report["training_authorized"] is False
    assert report["labels_admitted"] == 0
    assert report["label_mutated"] is False


def test_exact_view_matches_same_aliquot_and_same_chromosome(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"))],
        [row(key=("chr2", 150, "A", "G")),
         row(key=("chr7", 300, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    exact = report["views"]["exact"]
    assert exact["counts"]["pairs"] == 1
    pair = exact["pairs"][0]
    assert pair["target"]["key"] == ["chr2", 100, "A", "G"]
    assert pair["control"]["key"] == ["chr2", 150, "A", "G"]
    assert pair["target"]["sample_id"] == "S1"
    assert pair["control"]["sample_id"] == "S1"


def test_secondary_view_collapses_chromosome_inside_the_aliquot(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"))],
        [row(key=("chr7", 300, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["views"]["exact"]["counts"]["pairs"] == 0
    secondary = report["views"]["secondary"]
    assert secondary["counts"]["pairs"] == 1
    pair = secondary["pairs"][0]
    assert pair["target"]["key"] == ["chr2", 100, "A", "G"]
    assert pair["control"]["key"] == ["chr7", 300, "A", "G"]


def test_secondary_view_never_crosses_aliquots(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(sample_id="S1", key=("chr2", 100, "A", "G"))],
        [row(sample_id="S2", key=("chr7", 300, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["views"]["secondary"]["counts"]["pairs"] == 0
    entry = report["views"]["secondary"]["targets"][0]
    assert entry["status"] == "unmatched"
    assert entry["unmatched_reason"] == "no_eligible_control"


def test_unequal_tumor_depth_band_excludes_the_control(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), tumor_depth=25)],
        [row(key=("chr2", 150, "A", "G"), tumor_depth=35)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    for view in ("exact", "secondary"):
        assert report["views"][view]["counts"]["pairs"] == 0
        entry = report["views"][view]["targets"][0]
        assert entry["available_controls"] == 0
        assert entry["unmatched_reason"] == "no_eligible_control"


def test_unequal_normal_depth_band_excludes_the_control(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), normal_depth=30)],
        [row(key=("chr2", 150, "A", "G"), normal_depth=45)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["views"]["exact"]["counts"]["pairs"] == 0
    assert report["views"]["secondary"]["counts"]["pairs"] == 0
    assert report["views"]["secondary"]["targets"][0]["available_controls"] == 0


def test_matched_normal_depth_band_is_shared_by_both_bands(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), normal_depth=45)],
        [row(key=("chr2", 150, "A", "G"), normal_depth=60)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["views"]["exact"]["counts"]["pairs"] == 1
    assert report["views"]["exact"]["pairs"][0]["normal_depth_band"] == "40_plus"


def test_ineligible_rows_are_kept_and_counted(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr2", 101, "A", "G"), tumor_alt=3),
         row(key=("chr2", 102, "A", "G"), normal_alt=1),
         row(key=("chr2", 103, "A", "G"), tumor_depth=15)],
        [row(key=("chr2", 150, "A", "G"), tumor_alt=1)])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    counts = report["views"]["exact"]["counts"]
    assert counts["targets"] == 4
    assert counts["eligible_targets"] == 1
    assert counts["ineligible_targets"] == 3
    assert counts["controls"] == 1
    assert counts["eligible_controls"] == 0
    assert counts["ineligible_controls"] == 1
    assert counts["pairs"] == 0
    assert len(report["views"]["exact"]["ineligible_targets"]) == 3
    reasons = {tuple(item["key"]): item["ineligible_reasons"]
               for item in report["views"]["exact"]["ineligible_targets"]}
    assert all(item["eligible"] is False
               for item in report["views"]["exact"]["ineligible_targets"])
    assert "tumor_alt_not_two" in reasons[("chr2", 101, "A", "G")]
    assert "normal_alt_not_zero" in reasons[("chr2", 102, "A", "G")]
    assert "tumor_depth_out_of_band" in reasons[("chr2", 103, "A", "G")]


def test_ineligible_target_is_reported_as_ineligible(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G"), tumor_alt=4)],
        [row(key=("chr2", 150, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    entry = report["views"]["exact"]["targets"][0]
    assert entry["eligible"] is False
    assert entry["status"] == "ineligible"
    assert entry["matched_control"] is None
    assert entry["available_controls"] == 0


def test_one_control_is_never_reused_within_a_view(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr2", 101, "A", "G"))],
        [row(key=("chr2", 150, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    exact = report["views"]["exact"]
    assert exact["counts"]["pairs"] == 1
    assert exact["counts"]["unused_controls"] == 0
    used = [(pair["target"]["key"], pair["control"]["key"]) for pair in exact["pairs"]]
    assert used == [(["chr2", 100, "A", "G"], ["chr2", 150, "A", "G"])]
    statuses = {tuple(item["key"]): item["status"] for item in exact["targets"]}
    assert statuses[("chr2", 100, "A", "G")] == "matched"
    assert statuses[("chr2", 101, "A", "G")] == "unmatched"
    loser = [item for item in exact["targets"]
             if tuple(item["key"]) == ("chr2", 101, "A", "G")][0]
    assert loser["unmatched_reason"] == "controls_exhausted"
    assert loser["available_controls"] == 1


def test_a_control_may_be_used_once_per_view_independently(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr2", 100, "A", "G")),
         row(key=("chr7", 200, "C", "T"))],
        [row(key=("chr2", 150, "A", "G"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["views"]["exact"]["counts"]["pairs"] == 1
    assert report["views"]["secondary"]["counts"]["pairs"] == 1


def test_empty_controls_produce_no_pair_and_keep_the_targets(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [row(key=("chr2", 100, "A", "G"))], [])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    for view in ("exact", "secondary"):
        counts = report["views"][view]["counts"]
        assert counts["controls"] == 0
        assert counts["pairs"] == 0
        assert counts["unmatched_targets"] == 1
        entry = report["views"][view]["targets"][0]
        assert entry["status"] == "unmatched"
        assert entry["unmatched_reason"] == "no_eligible_control"


def test_permuted_ledger_order_replays_the_same_match(tmp_path):
    targets = [row(key=("chr2", 100, "A", "G")), row(key=("chr2", 101, "A", "G"))]
    controls = [row(key=("chr2", 150, "A", "G")), row(key=("chr2", 151, "A", "G"))]
    first = write_ledger(tmp_path / "first.json", targets, controls)
    second = write_ledger(tmp_path / "second.json", list(reversed(targets)),
                           list(reversed(controls)))

    assert invoke(tmp_path, first).returncode == 0
    assert invoke(tmp_path, second, outdir=tmp_path / "out2").returncode == 0

    report_a = load_report(tmp_path)
    report_b = load_report(tmp_path, "out2")
    assert report_a["views"] == report_b["views"]
    assert report_a["views"]["exact"]["pairs"] == [
        {"target": {"donor": "D1", "key": ["chr2", 100, "A", "G"], "sample_id": "S1"},
         "control": {"donor": "D1", "key": ["chr2", 150, "A", "G"], "sample_id": "S1"},
         "normal_depth_band": "20_39",
         "tumor_depth_band": "20_29"},
        {"target": {"donor": "D1", "key": ["chr2", 101, "A", "G"], "sample_id": "S1"},
         "control": {"donor": "D1", "key": ["chr2", 151, "A", "G"], "sample_id": "S1"},
         "normal_depth_band": "20_39",
         "tumor_depth_band": "20_29"}]


def test_pairs_are_ordered_by_target_key(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(key=("chr5", 500, "G", "A")), row(key=("chr2", 100, "A", "G"))],
        [row(key=("chr2", 150, "A", "G")), row(key=("chr5", 550, "G", "A"))])
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    pairs = report["views"]["exact"]["pairs"]
    assert [pair["target"]["key"] for pair in pairs] == [
        ["chr2", 100, "A", "G"], ["chr5", 500, "G", "A"]]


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
    ledger = write_ledger(tmp_path / "ledger.json", [row(donor="D_reserved")])
    assert "reserved donor" in failure(tmp_path, ledger)


def test_duplicate_specimen_allele_within_an_arm_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [row(key=("chr2", 100, "A", "G")), row(key=("chr2", 100, "A", "G"))])
    assert "duplicate" in failure(tmp_path, ledger)


def test_duplicate_specimen_allele_across_arms_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [row(key=("chr2", 100, "A", "G"))],
                          [row(key=("chr2", 100, "A", "G"))])
    assert "duplicate" in failure(tmp_path, ledger)


def test_inconsistent_alias_mapping_is_rejected(tmp_path):
    ledger = write_ledger(
        tmp_path / "ledger.json",
        [row(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G")),
         row(sample_id="S1", donor="D2", key=("chr2", 101, "A", "G"))])
    assert "alias" in failure(tmp_path, ledger)


def test_undeclared_row_field_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(label="Somatic")])
    assert "undeclared field" in failure(tmp_path, ledger)


def test_missing_row_field_is_rejected(tmp_path):
    broken = row()
    del broken["normal_alt"]
    ledger = write_ledger(tmp_path / "ledger.json", [broken])
    assert "missing field" in failure(tmp_path, ledger)


def test_undeclared_ledger_field_is_rejected(tmp_path):
    payload = {"reference": "GRCh38", "reserved_donors": ["D_reserved"],
               "targets": [row()], "controls": [], "extra": 1}
    path = tmp_path / "ledger.json"
    path.write_text(json.dumps(payload) + "\n", encoding="utf-8")
    assert "undeclared field" in failure(tmp_path, path)


def test_empty_reserved_donors_are_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row()], reserved=())
    assert "reserved" in failure(tmp_path, ledger)


def test_empty_targets_are_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [], [row()])
    assert "targets" in failure(tmp_path, ledger)


def test_negative_count_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(tumor_depth=-1)])
    assert "tumor_depth" in failure(tmp_path, ledger)


def test_alt_above_depth_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(tumor_depth=1, tumor_alt=2)])
    assert "tumor_alt" in failure(tmp_path, ledger)


def test_boolean_count_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(tumor_alt=True)])
    assert "tumor_alt" in failure(tmp_path, ledger)


def test_non_canonical_chromosome_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row(key=("chr1", 100, "A", "G"))])
    assert "chr2" in failure(tmp_path, ledger)


def test_non_grch38_reference_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [row()], reference="hg19")
    assert "GRCh38" in failure(tmp_path, ledger)


@pytest.mark.parametrize(("sample_id","donor","reserved"), [
    ("S1","D_reserved ",RESERVED),
    ("  ","D1",RESERVED),
    ("S1","D1",("D_reserved ",)),
])
def test_padded_identity_cannot_pass_split_gate(tmp_path,sample_id,donor,reserved):
    ledger = write_ledger(tmp_path / "ledger.json", [row(sample_id=sample_id,donor=donor)], reserved=reserved)
    assert "identity" in failure(tmp_path,ledger)


@pytest.mark.parametrize(("target_t","control_t","target_n","control_n","pairs"), [
    (20,29,20,39,1), (29,30,20,39,0), (30,39,40,40,1),
    (30,40,40,40,0), (29,29,39,40,0), (20,20,19,20,0),
])
def test_depth_band_boundaries(tmp_path,target_t,control_t,target_n,control_n,pairs):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [row(tumor_depth=target_t,normal_depth=target_n)],
                          [row(key=("chr2",150,"A","G"),tumor_depth=control_t,normal_depth=control_n)])
    result = invoke(tmp_path,ledger)
    assert result.returncode == 0, result.stderr
    assert load_report(tmp_path)["views"]["exact"]["counts"]["pairs"] == pairs
