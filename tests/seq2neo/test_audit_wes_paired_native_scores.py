"""Exercise the paired WES native score diagnostic at its CLI boundary."""

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_paired_native_scores.py")

KEYS = {
    "K1": ("chr1", 100, "A", "G"),
    "K2": ("chr1", 200, "C", "T"),
    "K3": ("chr2", 100, "G", "A"),
    "K4": ("chr2", 200, "T", "C"),
    "K5": ("chr3", 100, "A", "C"),
    "K6": ("chr3", 200, "G", "T"),
    "I1": ("chr4", 100, "A", "G"),
    "I2": ("chr4", 200, "C", "T"),
    "I3": ("chr5", 100, "G", "A"),
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def row(key, *, highconf=False, other_truth=False, corrected_alt2=False,
        baseline_pass=False, evo_status="missing", margin=None,
        ds_status="unavailable", probabilities=None, ds_final_pass=False):
    """Build one ledger row with every declared field present."""
    return {
        "key": list(key),
        "highconf": highconf,
        "other_truth": other_truth,
        "corrected_alt2": corrected_alt2,
        "baseline_pass": baseline_pass,
        "evo_status": evo_status,
        "evo_somatic_margin": margin,
        "ds_status": ds_status,
        "ds_probabilities": probabilities,
        "ds_final_pass": ds_final_pass,
    }


def ll_dna_rows():
    """LL DNA rows: native DNA EvoSomatic scores and the shared DNA evidence."""
    return [
        row(KEYS["K1"], highconf=True, corrected_alt2=True, baseline_pass=True,
            evo_status="scored", margin=2.0, ds_status="scored",
            probabilities=[[0.1, 0.1, 0.8]], ds_final_pass=True),
        row(KEYS["K2"], corrected_alt2=True, baseline_pass=True,
            evo_status="scored", margin=1.5, ds_status="scored",
            probabilities=[[0.05, 0.9, 0.05]], ds_final_pass=True),
        row(KEYS["K3"], evo_status="scored", margin=-0.5, ds_status="scored",
            probabilities=[[0.2, 0.2, 0.6]], ds_final_pass=False),
        row(KEYS["K4"], highconf=True, baseline_pass=True,
            ds_status="no_start", ds_final_pass=False),
        row(KEYS["K5"], corrected_alt2=True, baseline_pass=True,
            evo_status="scored", margin=0.0, ds_status="scored",
            probabilities=[[0.7, 0.2, 0.1]], ds_final_pass=True),
        row(KEYS["K6"], other_truth=True, baseline_pass=True,
            evo_status="scored", margin=0.5, ds_status="scored",
            probabilities=[[0.05, 0.1, 0.85]], ds_final_pass=True),
    ]


def ll_dna_rna_rows():
    """LL DNA+RNA rows: native DNA+RNA EvoSomatic scores, same DNA evidence."""
    return [
        row(KEYS["K1"], highconf=True, corrected_alt2=True, baseline_pass=True,
            evo_status="scored", margin=0.2, ds_status="scored",
            probabilities=[[0.1, 0.1, 0.8]], ds_final_pass=True),
        row(KEYS["K2"], corrected_alt2=True,
            ds_status="scored", probabilities=[[0.05, 0.9, 0.05]], ds_final_pass=True),
        row(KEYS["K3"], baseline_pass=True, evo_status="scored", margin=-1.0,
            ds_status="scored", probabilities=[[0.2, 0.2, 0.6]], ds_final_pass=False),
        row(KEYS["K4"], highconf=True, baseline_pass=True, evo_status="nominated",
            ds_status="no_start", ds_final_pass=False),
        row(KEYS["K5"], corrected_alt2=True, baseline_pass=True,
            evo_status="scored", margin=1.0, ds_status="scored",
            probabilities=[[0.7, 0.2, 0.1]], ds_final_pass=True),
        row(KEYS["K6"], other_truth=True, evo_status="scored", margin=-0.2,
            ds_status="scored", probabilities=[[0.05, 0.1, 0.85]], ds_final_pass=False),
    ]


def il_rows():
    """IL DNA rows: final VCF classes only, no raw model output."""
    return [
        row(KEYS["I1"], highconf=True, corrected_alt2=True, baseline_pass=True,
            evo_status="scored", margin=1.2, ds_final_pass=True),
        row(KEYS["I2"], corrected_alt2=True, baseline_pass=True, ds_final_pass=False),
        row(KEYS["I3"], evo_status="nominated"),
    ]


def base_ledger():
    """The synthetic three-panel ledger used by most tests."""
    return {
        "reference": "GRCh38",
        "panels": [
            {"panel": "LL", "mode": "dna", "raw_available": True,
             "rows": ll_dna_rows()},
            {"panel": "LL", "mode": "dna_rna", "raw_available": True,
             "rows": ll_dna_rna_rows()},
            {"panel": "IL", "mode": "dna", "raw_available": False,
             "rows": il_rows()},
        ],
    }


def panel_entry(ledger, panel, mode):
    for entry in ledger["panels"]:
        if entry["panel"] == panel and entry["mode"] == mode:
            return entry
    raise AssertionError(f"no {panel}/{mode} entry")


def row_at(ledger, panel, mode, key):
    for record in panel_entry(ledger, panel, mode)["rows"]:
        if tuple(record["key"]) == tuple(key):
            return record
    raise AssertionError(f"no row at {key} in {panel}/{mode}")


def write_ledger(path, ledger=None):
    ledger = base_ledger() if ledger is None else ledger
    path.write_text(json.dumps(ledger, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def ledger(tmp_path):
    return write_ledger(tmp_path / "ledger.json")


def invoke(tmp_path, ledger, *, outdir=None, sha=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--ledger", str(ledger), "--ledger-sha256", sha or digest(ledger),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def load_report(tmp_path):
    return json.loads((tmp_path / "out/report.json").read_text())


def test_report_publishes_bound_ledger_and_panel_metrics(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_paired_native_scores.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["ledger"]["sha256"] == digest(ledger)
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert "observational" in report["scope"]
    assert report["training_authorized"] is False
    assert report["label_mutated"] is False

    panels = report["panels"]
    assert sorted(panels) == ["IL/dna", "LL/dna", "LL/dna_rna"]
    ll = panels["LL/dna"]
    assert ll["panel"] == "LL"
    assert ll["mode"] == "dna"
    assert ll["raw_available"] is True
    assert ll["row_count"] == 6
    assert ll["evo"]["prepared"] == 5
    assert ll["evo"]["by_status"] == {"missing": 1, "nominated": 0, "scored": 5}
    assert ll["deepsomatic"]["by_status"]["scored"] == 5
    assert ll["deepsomatic"]["argmax"] == {"Reference": 1, "Germline": 1,
                                           "Somatic": 3, "unresolved": 0}
    assert ll["final_stage"] == {"evo_pass": 5, "ds_pass": 4, "exact_overlap": 4,
                                 "agree": 5, "disagree": 1}
    assert ll["raw"]["paired"] == 5


def test_group_denominators_separate_truth_from_fp_proxies(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    groups = report["panels"]["LL/dna"]["groups"]

    assert groups["highconf"]["rows"] == 2
    assert groups["corrected_alt2_highconf"]["rows"] == 1
    assert groups["corrected_alt2_fp_proxies"]["rows"] == 2
    assert groups["all_fp_proxies"]["rows"] == 3
    assert groups["corrected_alt2_fp_proxies"]["baseline_calls"] == 2
    assert groups["corrected_alt2_fp_proxies"]["proposed_calls"] == 0
    assert groups["corrected_alt2_fp_proxies"]["removed"] == 2
    assert groups["highconf"]["protected_losses"] == 0


def test_other_recorded_truth_is_excluded_from_proxy_counts(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    ll = report["panels"]["LL/dna"]
    keyed = {tuple(item["key"]): item for item in ll["rows"]}
    other_truth = keyed[KEYS["K6"]]

    assert other_truth["other_truth"] is True
    assert "all_fp_proxies" not in other_truth["groups"]
    assert "highconf" not in other_truth["groups"]
    assert ll["groups"]["all_fp_proxies"]["rows"] == 3


def test_chr1_and_other_contigs_are_reported_separately(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    scopes = report["panels"]["LL/dna"]["scopes"]

    assert scopes["all"]["rows"] == 6
    assert scopes["chr1"]["rows"] == 2
    assert scopes["other"]["rows"] == 4
    assert scopes["chr1"]["groups"]["highconf"]["rows"] == 1
    assert scopes["other"]["groups"]["highconf"]["rows"] == 1
    assert scopes["chr1"]["groups"]["corrected_alt2_fp_proxies"]["removed"] == 1
    assert scopes["other"]["groups"]["corrected_alt2_fp_proxies"]["removed"] == 1


def test_fixed_diagnostic_suppresses_only_unambiguous_non_somatic_winners(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    diagnostic = report["panels"]["LL/dna"]["diagnostic"]

    assert diagnostic["baseline_calls"] == 5
    assert diagnostic["proposed_calls"] == 3
    assert diagnostic["removed"] == 2
    assert diagnostic["removed_keys"]["corrected_alt2_fp_proxies"] == [
        list(KEYS["K2"]), list(KEYS["K5"])]
    assert diagnostic["removed_keys"]["all_fp_proxies"] == [
        list(KEYS["K2"]), list(KEYS["K5"])]
    assert diagnostic["removed_keys"]["highconf"] == []

    keyed = {tuple(item["key"]): item for item in report["panels"]["LL/dna"]["rows"]}
    assert keyed[KEYS["K2"]]["suppressed"] is True
    assert keyed[KEYS["K1"]]["suppressed"] is False
    assert keyed[KEYS["K3"]]["suppressed"] is False


def test_baseline_pass_without_scored_occurrence_abstains(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    diagnostic = report["panels"]["LL/dna"]["diagnostic"]
    keyed = {tuple(item["key"]): item for item in report["panels"]["LL/dna"]["rows"]}

    assert keyed[KEYS["K4"]]["ds_status"] == "no_start"
    assert keyed[KEYS["K4"]]["suppressed"] is False
    assert keyed[KEYS["K4"]]["abstention"] == "unavailable"
    assert diagnostic["abstentions"]["total"] == 1
    assert diagnostic["abstentions"]["unavailable"] == 1
    assert diagnostic["abstentions"]["unresolved"] == 0
    assert diagnostic["abstentions"]["keys"] == [list(KEYS["K4"])]


def test_tied_raw_occurrence_is_ambiguous_and_never_suppresses(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    record = row_at(document, "LL", "dna", KEYS["K2"])
    record["ds_probabilities"] = [[0.5, 0.5, 0.0]]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    ll = report["panels"]["LL/dna"]
    keyed = {tuple(item["key"]): item for item in ll["rows"]}

    assert keyed[KEYS["K2"]]["ds_resolution"] == "ambiguous"
    assert keyed[KEYS["K2"]]["ds_argmax"] is None
    assert keyed[KEYS["K2"]]["suppressed"] is False
    assert keyed[KEYS["K2"]]["abstention"] == "unresolved"
    assert ll["deepsomatic"]["ambiguous"] == 1
    assert ll["diagnostic"]["abstentions"]["unresolved"] == 1
    assert ll["diagnostic"]["removed"] == 1


def test_inconsistent_raw_occurrences_are_ambiguous_and_never_suppress(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    record = row_at(document, "LL", "dna", KEYS["K2"])
    record["ds_probabilities"] = [[0.6, 0.3, 0.1], [0.1, 0.1, 0.8]]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    ll = report["panels"]["LL/dna"]
    keyed = {tuple(item["key"]): item for item in ll["rows"]}

    assert keyed[KEYS["K2"]]["ds_resolution"] == "ambiguous"
    assert keyed[KEYS["K2"]]["suppressed"] is False
    assert ll["diagnostic"]["removed"] == 1


def test_duplicate_raw_observations_with_one_winner_stay_unambiguous(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    record = row_at(document, "LL", "dna", KEYS["K2"])
    record["ds_probabilities"] = [[0.6, 0.3, 0.1], [0.7, 0.2, 0.1]]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    ll = report["panels"]["LL/dna"]
    keyed = {tuple(item["key"]): item for item in ll["rows"]}

    assert keyed[KEYS["K2"]]["ds_resolution"] == "scored"
    assert keyed[KEYS["K2"]]["ds_argmax"] == "Reference"
    assert keyed[KEYS["K2"]]["suppressed"] is True
    assert ll["diagnostic"]["removed"] == 2


def test_raw_paired_discordance_reports_both_directions(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    raw = report["panels"]["LL/dna"]["raw"]

    assert raw["paired"] == 5
    assert raw["evo_somatic_ds_non_somatic"] == 1
    assert raw["evo_non_somatic_ds_somatic"] == 1
    assert raw["both_somatic"] == 2
    assert raw["both_non_somatic"] == 1

    ll_rna = report["panels"]["LL/dna_rna"]["raw"]
    assert ll_rna["paired"] == 4
    assert ll_rna["evo_somatic_ds_non_somatic"] == 1
    assert ll_rna["evo_non_somatic_ds_somatic"] == 2


def test_exact_zero_evo_margin_is_non_somatic(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    keyed = {tuple(item["key"]): item for item in report["panels"]["LL/dna"]["rows"]}

    assert keyed[KEYS["K5"]]["evo_somatic_margin"] == 0.0
    assert keyed[KEYS["K5"]]["evo_class"] == "non_somatic"


def test_missing_il_raw_evidence_holds_the_study_gate(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    il = report["panels"]["IL/dna"]

    assert il["raw_available"] is False
    assert il["deepsomatic"]["by_status"]["unavailable"] == 3
    assert il["raw"]["paired"] == 0
    assert il["final_stage"]["evo_pass"] == 2
    assert il["final_stage"]["ds_pass"] == 1
    assert il["gate"]["status"] == "hold"
    assert any("raw evidence" in reason for reason in il["gate"]["reasons"])
    assert report["gate"]["status"] == "hold"
    assert any(reason.startswith("IL/dna") for reason in report["gate"]["reasons"])


def test_loss_of_protected_truth_holds_the_panel_and_study_gate(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    record = row_at(document, "LL", "dna", KEYS["K1"])
    record["ds_probabilities"] = [[0.8, 0.1, 0.1]]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    ll = report["panels"]["LL/dna"]

    assert ll["groups"]["highconf"]["protected_losses"] == 1
    assert ll["groups"]["corrected_alt2_highconf"]["protected_losses"] == 1
    assert ll["gate"]["status"] == "hold"
    assert any("protected truth" in reason for reason in ll["gate"]["reasons"])
    assert report["gate"]["status"] == "hold"


def test_panel_with_raw_evidence_and_proxy_reduction_clears_its_gate(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["panels"]["LL/dna"]["gate"]["status"] == "clear"
    assert report["panels"]["LL/dna_rna"]["gate"]["status"] == "clear"
    assert report["panels"]["LL/dna"]["gate"]["reasons"] == []


def test_dual_ll_truth_disagreement_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna_rna", KEYS["K2"])["corrected_alt2"] = False
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "corrected_alt2" in result.stderr


def test_dual_ll_highconf_disagreement_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna_rna", KEYS["K1"])["highconf"] = False
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "highconf" in result.stderr


def test_dual_ll_key_disagreement_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna_rna", KEYS["K6"])["key"] = list(("chr7", 300, "A", "T"))
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "agree" in result.stderr


def test_duplicate_exact_allele_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    entry = panel_entry(document, "LL", "dna")
    entry["rows"].append(copy.deepcopy(entry["rows"][0]))
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "duplicate" in result.stderr


def test_duplicate_mode_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    entry = panel_entry(document, "LL", "dna")
    document["panels"].append(copy.deepcopy(entry))
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "duplicate" in result.stderr


def test_wrong_panel_count_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    document["panels"] = document["panels"][:2]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "exactly three panel entries" in result.stderr


def test_checksum_mismatch_is_rejected(tmp_path, ledger):
    result = invoke(tmp_path, ledger, sha="0" * 64)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr


def test_non_grch38_ledger_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    document["reference"] = "GRCh37"
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "GRCh38" in result.stderr


def test_duplicate_json_field_is_rejected(tmp_path, ledger):
    payload = json.loads(ledger.read_text())
    ledger.write_text(json.dumps(payload)[:-1] + ', "reference": "GRCh38"}\n',
                      encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "duplicate JSON field" in result.stderr


def test_conflicting_truth_flags_are_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["other_truth"] = True
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "conflicting truth flags" in result.stderr


def test_non_boolean_flag_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["baseline_pass"] = "yes"
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "baseline_pass" in result.stderr


def test_unknown_evo_status_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["evo_status"] = "prepared"
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "evo_status" in result.stderr


def test_unknown_ds_status_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["ds_status"] = "scored_ish"
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "ds_status" in result.stderr


def test_margin_must_be_null_unless_scored(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K4"])["evo_somatic_margin"] = 1.0
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "evo_somatic_margin" in result.stderr


def test_scored_row_requires_a_margin(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["evo_somatic_margin"] = None
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "evo_somatic_margin" in result.stderr


def test_probabilities_must_be_null_unless_scored(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K4"])["ds_probabilities"] = [[0.1, 0.1, 0.8]]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "ds_probabilities" in result.stderr


def test_scored_row_requires_probabilities(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["ds_probabilities"] = None
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "ds_probabilities" in result.stderr


def test_probabilities_must_sum_to_one(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["ds_probabilities"] = [[0.1, 0.1, 0.1]]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "summing to one" in result.stderr


def test_contradictory_raw_availability_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    panel_entry(document, "LL", "dna_rna")["raw_available"] = False
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "raw availability" in result.stderr


def test_scored_row_in_a_panel_without_raw_evidence_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    panel_entry(document, "IL", "dna")["raw_available"] = False
    row_at(document, "IL", "dna", KEYS["I1"])["ds_status"] = "scored"
    row_at(document, "IL", "dna", KEYS["I1"])["ds_probabilities"] = [[0.1, 0.1, 0.8]]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "raw availability" in result.stderr


def test_invalid_canonical_snv_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"])["key"] = ["chr1", "100", "A", "G"]
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "invalid canonical SNV" in result.stderr


def test_empty_rows_are_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    panel_entry(document, "IL", "dna")["rows"] = []
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "nonempty row list" in result.stderr


def test_missing_row_field_is_rejected(tmp_path, ledger):
    document = json.loads(ledger.read_text())
    row_at(document, "LL", "dna", KEYS["K1"]).pop("ds_final_pass")
    ledger.write_text(json.dumps(document), encoding="utf-8")

    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "missing row fields" in result.stderr


def test_every_row_is_preserved_including_missing_stages(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    ll = report["panels"]["LL/dna"]
    keyed = {tuple(item["key"]): item for item in ll["rows"]}

    assert len(ll["rows"]) == 6
    assert keyed[KEYS["K4"]]["evo_status"] == "missing"
    assert keyed[KEYS["K4"]]["evo_somatic_margin"] is None
    assert keyed[KEYS["K4"]]["ds_status"] == "no_start"
    assert keyed[KEYS["K4"]]["ds_probabilities"] is None
    assert keyed[KEYS["K4"]]["proposed_pass"] is True


def test_output_directory_must_be_fresh(tmp_path, ledger):
    outdir = tmp_path / "out"
    outdir.mkdir()
    result = invoke(tmp_path, ledger, outdir=outdir)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr


def test_successful_run_leaves_only_the_report(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == ["report.json"]


def test_other_truth_with_alt2_is_valid_and_excluded_from_proxies(tmp_path):
    document = base_ledger()
    for mode in ("dna", "dna_rna"):
        row_at(document, "LL", mode, KEYS["K6"])["corrected_alt2"] = True
    result = invoke(tmp_path, write_ledger(tmp_path / "ledger.json", document))
    assert result.returncode == 0, result.stderr
    rows = load_report(tmp_path)["panels"]["LL/dna"]["rows"]
    record = next(r for r in rows if tuple(r["key"]) == KEYS["K6"])
    assert record["groups"] == []
    assert record["ds_final_pass"] is True


@pytest.mark.parametrize("status", ["no_start", "other_allele", "joint_only", "ambiguous"])
def test_raw_stage_cannot_be_claimed_when_archive_is_unavailable(tmp_path, status):
    document = base_ledger()
    row_at(document, "IL", "dna", KEYS["I1"])["ds_status"] = status
    result = invoke(tmp_path, write_ledger(tmp_path / "ledger.json", document))
    assert result.returncode == 2
    assert "raw availability" in result.stderr


def test_il_dna_rna_cannot_replace_required_il_dna(tmp_path):
    document = base_ledger()
    panel_entry(document, "IL", "dna")["mode"] = "dna_rna"
    result = invoke(tmp_path, write_ledger(tmp_path / "ledger.json", document))
    assert result.returncode == 2
    assert "IL dna" in result.stderr


@pytest.mark.parametrize("scenario", ["clear", "no protected baseline", "no reduction"])
def test_study_gate_requires_observable_recall_and_proxy_reduction(tmp_path, scenario):
    document = base_ledger()
    panel = panel_entry(document, "IL", "dna")
    panel["raw_available"] = True
    for record in panel["rows"]:
        record["ds_status"] = "no_start"
    for key, probability in ((KEYS["I1"], [0.1, 0.1, 0.8]),
                             (KEYS["I2"], [0.5000000001, 0.4999999999, 0])):
        record = row_at(document, "IL", "dna", key)
        record.update(ds_status="scored", ds_probabilities=[probability])
    if scenario == "no protected baseline":
        row_at(document, "IL", "dna", KEYS["I1"])["baseline_pass"] = False
    if scenario == "no reduction":
        row_at(document, "IL", "dna", KEYS["I2"])["baseline_pass"] = False
    result = invoke(tmp_path, write_ledger(tmp_path / "ledger.json", document))
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)
    if scenario == "clear":
        assert report["gate"] == {"status": "clear", "reasons": []}
    else:
        assert report["gate"]["status"] == "hold"
        assert len(report["gate"]["reasons"]) == 1
