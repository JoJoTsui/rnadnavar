"""Exercise the LL score freeze and its IL and FD replay at the CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/replay_wes_alt2_ll_score.py")

# The floor is fitted from the observed-normal protected LL row
# chr1:200 (log odds 0.25, normal 4 of 40), so its score is the minimum
# across both LL modes.
FLOOR = -1.6638552507264577

# (key, mode, group, log_odds, normal_depth, normal_alt)
LL_ROWS = [
    (("chr1", 100, "A", "G"), "dna", "protected", 1.0, 50, 0),
    (("chr1", 200, "C", "T"), "dna", "protected", 0.25, 40, 4),
    (("chr2", 100, "A", "T"), "dna_rna", "protected", 0.75, 60, 0),
    (("chr2", 200, "G", "A"), "dna_rna", "protected", 2.0, 60, 3),
    (("chr3", 100, "A", "C"), "dna", "proxy", 0.0, 30, 1),
    (("chr3", 200, "T", "C"), "dna", "proxy", 5.0, 30, 0),
    (("chr4", 100, "A", "G"), "dna_rna", "proxy", 0.0, 25, 2),
    (("chr4", 200, "C", "T"), "dna_rna", "proxy", 0.0, None, None),
    (("chr5", 100, "G", "T"), "dna", "protected", 3.0, None, None),
]

FD_ROWS = [
    (("chr10", 10, "A", "G"), "dna", "proxy", -1.0, 30, 0),
    (("chr10", 20, "A", "G"), "dna", "proxy", -2.0, 30, 0),
    (("chr10", 30, "A", "G"), "dna", "proxy", -3.0, 30, 1),
    (("chr10", 40, "A", "G"), "dna", "proxy", 0.0, None, None),
    (("chr10", 50, "A", "G"), "dna", "proxy", -5.0, 30, 0),
    (("chr11", 10, "C", "T"), "dna", "protected", -1.0, 30, 0),
    (("chr11", 20, "C", "T"), "dna", "protected", 3.0, 30, 0),
    (("chr11", 30, "C", "T"), "dna", "protected", 0.0, None, None),
    (("chr12", 10, "A", "T"), "dna_rna", "proxy", -2.0, 30, 0),
    (("chr12", 20, "A", "T"), "dna_rna", "proxy", 1.0, 30, 0),
    (("chr12", 30, "A", "T"), "dna_rna", "proxy", -1.0, None, None),
    (("chr12", 40, "A", "T"), "dna_rna", "proxy", -4.0, 30, 2),
    (("chr12", 50, "A", "T"), "dna_rna", "proxy", 0.5, 30, 0),
    (("chr13", 10, "G", "C"), "dna_rna", "protected", -1.0, 30, 0),
    (("chr13", 20, "G", "C"), "dna_rna", "protected", 2.0, 30, 0),
    (("chr13", 30, "G", "C"), "dna_rna", "protected", 0.0, None, None),
]

IL_ROWS = [
    (("chr20", 10, "A", "G"), "dna", "proxy", -1.0, 30, 0),
    (("chr20", 20, "A", "G"), "dna", "proxy", -2.0, 30, 0),
    (("chr20", 30, "A", "G"), "dna", "proxy", 0.0, None, None),
    (("chr20", 40, "A", "G"), "dna", "protected", -1.0, 30, 0),
    (("chr20", 50, "A", "G"), "dna", "protected", 2.0, 30, 0),
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_panel(path, panel, rows=None, *, reference="GRCh38"):
    rows = LL_ROWS if rows is None and panel == "LL" else rows
    payload = {
        "reference": reference,
        "panel": panel,
        "rows": [{"key": list(key), "mode": mode, "group": group,
                  "log_odds": log_odds, "normal_depth": depth, "normal_alt": alt}
                 for key, mode, group, log_odds, depth, alt in rows],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def run_fit(panel, outdir, *, panel_sha=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT), "fit",
         "--panel", str(panel), "--panel-sha256", panel_sha or digest(panel),
         "--outdir", str(outdir)],
        check=False, capture_output=True, text=True)


def run_apply(panel, policy, outdir, *, panel_sha=None, policy_sha=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT), "apply",
         "--panel", str(panel), "--panel-sha256", panel_sha or digest(panel),
         "--policy", str(policy), "--policy-sha256", policy_sha or digest(policy),
         "--outdir", str(outdir)],
        check=False, capture_output=True, text=True)


@pytest.fixture
def ll_policy(tmp_path):
    """Fit the LL policy once and hand back its directory."""
    panel = write_panel(tmp_path / "ll.json", "LL")
    outdir = tmp_path / "fit"
    result = run_fit(panel, outdir)
    assert result.returncode == 0, result.stderr
    return outdir


def read_json(path):
    return json.loads(Path(path).read_text())


def test_fit_writes_a_bound_policy_and_a_report(tmp_path):
    panel = write_panel(tmp_path / "ll.json", "LL")
    outdir = tmp_path / "fit"
    result = run_fit(panel, outdir)
    assert result.returncode == 0, result.stderr
    assert sorted(path.name for path in outdir.iterdir()) == ["policy.json", "report.json"]

    policy = read_json(outdir / "policy.json")
    assert policy["schema"] == "wes_alt2_ll_score_policy.v1"
    assert policy["method"] == "wes_alt2_ll_score_replay"
    assert policy["reference"] == "GRCh38"
    assert policy["floor"] == pytest.approx(FLOOR)
    assert policy["fit"]["panel"] == "LL"
    assert policy["fit"]["input_sha256"] == digest(panel)
    assert policy["fit"]["rows"] == len(LL_ROWS)
    assert policy["fit"]["assessable_protected"] == {"dna": 2, "dna_rna": 2}


def test_fit_report_carries_the_floor_and_no_verdict(tmp_path):
    panel = write_panel(tmp_path / "ll.json", "LL")
    outdir = tmp_path / "fit"
    assert run_fit(panel, outdir).returncode == 0
    report = read_json(outdir / "report.json")

    assert report["schema"] == "wes_alt2_ll_score_replay.v1"
    assert report["method"] == "wes_alt2_ll_score_replay"
    assert report["panel"] == "LL"
    assert report["scope"] == {"donor": "same_donor"}
    assert report["inputs"]["panel"]["sha256"] == digest(panel)
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["floor"] == pytest.approx(FLOOR)
    assert report["technical_pass"] is None
    assert report["fit"]["assessable_protected"] == {"dna": 2, "dna_rna": 2}


def test_fit_report_lists_per_mode_denominators_and_removed_keys(tmp_path):
    panel = write_panel(tmp_path / "ll.json", "LL")
    outdir = tmp_path / "fit"
    assert run_fit(panel, outdir).returncode == 0
    modes = read_json(outdir / "report.json")["modes"]

    assert set(modes) == {"dna", "dna_rna"}
    assert modes["dna"]["proxies"] == 2
    assert modes["dna"]["protected"] == 3
    assert modes["dna"]["missing_normal_proxies"] == 0
    assert modes["dna"]["missing_normal_protected"] == 1
    assert modes["dna"]["proxy_removed_keys"] == []
    assert modes["dna"]["protected_removed_keys"] == []
    assert modes["dna"]["pass"] is False

    assert modes["dna_rna"]["proxies"] == 2
    assert modes["dna_rna"]["protected"] == 2
    assert modes["dna_rna"]["missing_normal_proxies"] == 1
    assert modes["dna_rna"]["missing_normal_protected"] == 0
    assert modes["dna_rna"]["proxy_removed_keys"] == []
    assert modes["dna_rna"]["protected_removed_keys"] == []


def test_apply_fd_reports_both_modes_and_passes_the_technical_gate(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    outdir = tmp_path / "fd"
    result = run_apply(panel, ll_policy / "policy.json", outdir)
    assert result.returncode == 0, result.stderr
    report = read_json(outdir / "report.json")
    modes = report["modes"]

    assert report["panel"] == "FD"
    assert report["floor"] == pytest.approx(FLOOR)
    assert report["inputs"]["policy"]["sha256"] == digest(ll_policy / "policy.json")
    assert report["technical_pass"] is True

    assert modes["dna"]["proxies"] == 5
    assert modes["dna"]["protected"] == 3
    assert modes["dna"]["proxy_removed_keys"] == [["chr10", 20, "A", "G"],
                                                 ["chr10", 30, "A", "G"],
                                                 ["chr10", 50, "A", "G"]]
    assert modes["dna"]["protected_removed_keys"] == []
    assert modes["dna"]["missing_normal_proxies"] == 1
    assert modes["dna"]["missing_normal_protected"] == 1
    assert modes["dna"]["pass"] is True

    assert modes["dna_rna"]["proxies"] == 5
    assert modes["dna_rna"]["protected"] == 3
    assert modes["dna_rna"]["proxy_removed_keys"] == [["chr12", 10, "A", "T"],
                                                      ["chr12", 40, "A", "T"]]
    assert modes["dna_rna"]["protected_removed_keys"] == []
    assert modes["dna_rna"]["missing_normal_proxies"] == 1
    assert modes["dna_rna"]["missing_normal_protected"] == 1
    assert modes["dna_rna"]["pass"] is True


def test_apply_fd_fails_when_a_protected_row_is_removed(tmp_path, ll_policy):
    rows = [(key, mode, group, (-2.0 if key == ("chr13", 20, "G", "C") else log_odds),
             depth, alt)
            for key, mode, group, log_odds, depth, alt in FD_ROWS]
    panel = write_panel(tmp_path / "fd.json", "FD", rows)
    outdir = tmp_path / "fd"
    assert run_apply(panel, ll_policy / "policy.json", outdir).returncode == 0
    report = read_json(outdir / "report.json")

    assert report["modes"]["dna_rna"]["protected_removed_keys"] == [["chr13", 20, "G", "C"]]
    assert report["modes"]["dna_rna"]["pass"] is False
    assert report["technical_pass"] is False


def test_apply_fd_fails_below_twenty_percent_proxy_reduction(tmp_path, ll_policy):
    rows = [(key, mode, group, (0.0 if group == "proxy" else log_odds), depth, alt)
            for key, mode, group, log_odds, depth, alt in FD_ROWS]
    panel = write_panel(tmp_path / "fd.json", "FD", rows)
    outdir = tmp_path / "fd"
    assert run_apply(panel, ll_policy / "policy.json", outdir).returncode == 0
    report = read_json(outdir / "report.json")

    assert report["modes"]["dna"]["proxy_removed_keys"] == []
    assert report["modes"]["dna"]["pass"] is False
    assert report["technical_pass"] is False


def test_apply_il_is_dna_only_and_reports_no_verdict(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "il.json", "IL", IL_ROWS)
    outdir = tmp_path / "il"
    result = run_apply(panel, ll_policy / "policy.json", outdir)
    assert result.returncode == 0, result.stderr
    report = read_json(outdir / "report.json")

    assert report["panel"] == "IL"
    assert set(report["modes"]) == {"dna"}
    assert report["technical_pass"] is None
    assert report["modes"]["dna"]["pass"] is True
    assert report["modes"]["dna"]["proxies"] == 3
    assert report["modes"]["dna"]["protected"] == 2
    assert report["modes"]["dna"]["proxy_removed_keys"] == [["chr20", 20, "A", "G"]]
    assert report["modes"]["dna"]["protected_removed_keys"] == []
    assert report["modes"]["dna"]["missing_normal_proxies"] == 1
    assert report["modes"]["dna"]["missing_normal_protected"] == 0


def test_a_tie_with_the_floor_is_kept(tmp_path, ll_policy):
    rows = [(("chr20", 60, "A", "G"), "dna", "proxy", FLOOR, 30, 0),
            (("chr20", 70, "A", "G"), "dna", "proxy", FLOOR - 0.5, 30, 0),
            (("chr20", 80, "A", "G"), "dna", "protected", FLOOR, 30, 0),
            (("chr20", 90, "A", "G"), "dna", "protected", 1.0, 30, 0)]
    panel = write_panel(tmp_path / "il.json", "IL", rows)
    outdir = tmp_path / "il"
    assert run_apply(panel, ll_policy / "policy.json", outdir).returncode == 0
    mode = read_json(outdir / "report.json")["modes"]["dna"]

    assert mode["proxy_removed_keys"] == [["chr20", 70, "A", "G"]]
    assert mode["protected_removed_keys"] == []


def test_a_row_without_normal_observation_is_always_kept(tmp_path, ll_policy):
    rows = [(("chr20", 30, "A", "G"), "dna", "proxy", -50.0, None, None),
            (("chr20", 40, "A", "G"), "dna", "protected", -50.0, None, None),
            (("chr20", 50, "A", "G"), "dna", "protected", 1.0, 30, 0)]
    panel = write_panel(tmp_path / "il.json", "IL", rows)
    outdir = tmp_path / "il"
    assert run_apply(panel, ll_policy / "policy.json", outdir).returncode == 0
    mode = read_json(outdir / "report.json")["modes"]["dna"]

    assert mode["proxy_removed_keys"] == []
    assert mode["protected_removed_keys"] == []
    assert mode["missing_normal_proxies"] == 1
    assert mode["missing_normal_protected"] == 1


def test_zero_normal_alt_scores_the_raw_log_odds(tmp_path, ll_policy):
    rows = [(("chr20", 10, "A", "G"), "dna", "proxy", 0.0, 30, 0),
            (("chr20", 20, "A", "G"), "dna", "proxy", -2.0, 30, 0),
            (("chr20", 40, "A", "G"), "dna", "protected", 1.0, 30, 0)]
    panel = write_panel(tmp_path / "il.json", "IL", rows)
    outdir = tmp_path / "il"
    assert run_apply(panel, ll_policy / "policy.json", outdir).returncode == 0
    mode = read_json(outdir / "report.json")["modes"]["dna"]

    # A zero alt count carries no evidence, so only the log odds decide.
    assert mode["proxy_removed_keys"] == [["chr20", 20, "A", "G"]]


def test_fit_rejects_a_non_ll_panel(tmp_path):
    panel = write_panel(tmp_path / "il.json", "IL", IL_ROWS)
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "is not accepted here" in result.stderr


def test_apply_rejects_the_ll_panel(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "ll.json", "LL")
    result = run_apply(panel, ll_policy / "policy.json", tmp_path / "out")
    assert result.returncode == 2
    assert "is not accepted here" in result.stderr


def test_apply_rejects_an_rna_mode_in_the_il_panel(tmp_path, ll_policy):
    rows = IL_ROWS + [(("chr21", 10, "A", "G"), "dna_rna", "proxy", 0.0, 30, 0),
                       (("chr21", 20, "A", "G"), "dna_rna", "protected", 1.0, 30, 0)]
    panel = write_panel(tmp_path / "il.json", "IL", rows)
    result = run_apply(panel, ll_policy / "policy.json", tmp_path / "out")
    assert result.returncode == 2
    assert "DNA only" in result.stderr


def test_apply_rejects_an_ll_policy_missing_the_dna_rna_mode_assessment(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    policy = read_json(ll_policy / "policy.json")
    policy["fit"]["assessable_protected"].pop("dna_rna")
    path = tmp_path / "policy.json"
    path.write_text(json.dumps(policy))
    result = run_apply(panel, path, tmp_path / "out")
    assert result.returncode == 2
    assert "assessable protected rows in mode dna_rna" in result.stderr


@pytest.mark.parametrize("mode", ["dna", "dna_rna"])
def test_apply_keeps_a_mode_with_all_protected_normal_observations_missing(tmp_path, ll_policy, mode):
    rows = [row for row in FD_ROWS if row[1] != mode or row[2] != "protected"]
    rows.append((("chr14", 10, "A", "G"), mode, "protected", 1.0, None, None))
    panel = write_panel(tmp_path / "fd.json", "FD", rows)
    result = run_apply(panel, ll_policy / "policy.json", tmp_path / "out")
    assert result.returncode == 0, result.stderr
    measured = read_json(tmp_path / "out/report.json")["modes"][mode]
    assert measured["missing_normal_protected"] == 1
    assert measured["protected_removed_keys"] == []


def test_fit_rejects_a_panel_without_a_mode(tmp_path):
    rows = [row for row in LL_ROWS if row[1] != "dna_rna"]
    panel = write_panel(tmp_path / "ll.json", "LL", rows)
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "no rows in mode dna_rna" in result.stderr


def test_fit_rejects_a_mode_without_both_groups(tmp_path):
    rows = [row for row in LL_ROWS if not (row[1] == "dna" and row[2] == "proxy")]
    panel = write_panel(tmp_path / "ll.json", "LL", rows)
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "no proxy rows in mode dna" in result.stderr


def test_fit_rejects_a_repeated_key_and_mode(tmp_path):
    rows = LL_ROWS + [(("chr1", 100, "A", "G"), "dna", "protected", 1.0, 50, 0)]
    panel = write_panel(tmp_path / "ll.json", "LL", rows)
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "duplicate panel allele" in result.stderr


def test_fit_rejects_conflicting_groups_for_one_allele(tmp_path):
    rows = LL_ROWS + [(("chr1", 100, "A", "G"), "dna_rna", "proxy", 1.0, 50, 0)]
    panel = write_panel(tmp_path / "ll.json", "LL", rows)
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "conflicting group" in result.stderr


@pytest.mark.parametrize("field", ["key", "mode", "group", "log_odds",
                                   "normal_depth", "normal_alt"])
def test_fit_rejects_a_missing_field(tmp_path, field):
    panel = write_panel(tmp_path / "ll.json", "LL")
    document = json.loads(panel.read_text())
    document["rows"][0].pop(field)
    panel.write_text(json.dumps(document))
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert f"missing {field} field" in result.stderr


@pytest.mark.parametrize("depth,alt", [(0, 0), (-5, 0), (10, 11), (10, -1),
                                       (10.5, 1), ("10", 1), (10, "1")])
def test_fit_rejects_invalid_normal_counts(tmp_path, depth, alt):
    panel = write_panel(tmp_path / "ll.json", "LL")
    document = json.loads(panel.read_text())
    document["rows"][0]["normal_depth"] = depth
    document["rows"][0]["normal_alt"] = alt
    panel.write_text(json.dumps(document))
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "normal counts" in result.stderr


@pytest.mark.parametrize("depth,alt", [(10, None), (None, 1)])
def test_fit_rejects_counts_that_are_not_jointly_null(tmp_path, depth, alt):
    panel = write_panel(tmp_path / "ll.json", "LL")
    document = json.loads(panel.read_text())
    document["rows"][0]["normal_depth"] = depth
    document["rows"][0]["normal_alt"] = alt
    panel.write_text(json.dumps(document))
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "jointly null" in result.stderr


@pytest.mark.parametrize("log_odds", ["1.0", True, None, float("nan"), float("inf")])
def test_fit_rejects_a_non_finite_log_odds(tmp_path, log_odds):
    panel = write_panel(tmp_path / "ll.json", "LL")
    document = json.loads(panel.read_text())
    document["rows"][0]["log_odds"] = log_odds
    panel.write_text(json.dumps(document))
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "finite number" in result.stderr


@pytest.mark.parametrize("key", [["chr1", 0, "A", "G"], ["chr1", 10, "N", "G"],
                                 ["chr1", 10, "A", "A"], ["chr1", 10, "A", "GT"]])
def test_fit_rejects_an_invalid_canonical_key(tmp_path, key):
    panel = write_panel(tmp_path / "ll.json", "LL")
    document = json.loads(panel.read_text())
    document["rows"][0]["key"] = key
    panel.write_text(json.dumps(document))
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "invalid canonical SNV" in result.stderr


def test_fit_rejects_a_non_grch38_panel(tmp_path):
    panel = write_panel(tmp_path / "ll.json", "LL", reference="GRCh37")
    result = run_fit(panel, tmp_path / "fit")
    assert result.returncode == 2
    assert "GRCh38" in result.stderr


def test_one_allele_may_appear_in_both_modes(tmp_path):
    rows = [(("chr1", 100, "A", "G"), "dna", "proxy", -3.0, 30, 0),
            (("chr1", 100, "A", "G"), "dna_rna", "proxy", -3.0, 30, 0),
            (("chr1", 200, "A", "G"), "dna", "protected", 1.0, 30, 0),
            (("chr2", 200, "A", "G"), "dna_rna", "protected", 1.0, 30, 0)]
    panel = write_panel(tmp_path / "ll.json", "LL", rows)
    outdir = tmp_path / "fit"
    result = run_fit(panel, outdir)
    assert result.returncode == 0, result.stderr
    modes = read_json(outdir / "report.json")["modes"]
    assert modes["dna"]["proxies"] == 1
    assert modes["dna_rna"]["proxies"] == 1
    assert modes["dna"]["proxy_removed_keys"] == [["chr1", 100, "A", "G"]]
    assert modes["dna_rna"]["proxy_removed_keys"] == [["chr1", 100, "A", "G"]]


def test_the_floor_is_one_shared_value_across_both_modes(tmp_path):
    rows = [(("chr1", 100, "A", "G"), "dna", "protected", 2.0, 30, 0),
            (("chr1", 200, "A", "G"), "dna", "protected", -3.0, 30, 0),
            (("chr2", 100, "A", "G"), "dna_rna", "protected", -3.0, 30, 0),
            (("chr2", 200, "A", "G"), "dna_rna", "protected", 1.0, 30, 0),
            (("chr3", 100, "A", "G"), "dna", "proxy", -2.5, 30, 0),
            (("chr3", 200, "A", "G"), "dna_rna", "proxy", -3.5, 30, 0)]
    panel = write_panel(tmp_path / "ll.json", "LL", rows)
    outdir = tmp_path / "fit"
    assert run_fit(panel, outdir).returncode == 0
    policy = read_json(outdir / "policy.json")
    assert policy["floor"] == pytest.approx(-3.0)

    modes = read_json(outdir / "report.json")["modes"]
    # The DNA proxy sits above the shared floor, the RNA proxy below it.
    assert modes["dna"]["proxy_removed_keys"] == []
    assert modes["dna_rna"]["proxy_removed_keys"] == [["chr3", 200, "A", "G"]]


def test_unrelated_panel_fields_are_ignored(tmp_path):
    panel = write_panel(tmp_path / "ll.json", "LL")
    document = json.loads(panel.read_text())
    document["donor"] = "HG008"
    document["rows"][0]["caller"] = "deepvariant"
    panel.write_text(json.dumps(document))
    outdir = tmp_path / "fit"
    result = run_fit(panel, outdir)
    assert result.returncode == 0, result.stderr
    report = read_json(outdir / "report.json")
    assert "donor" not in report
    assert "caller" not in json.dumps(report)


@pytest.mark.parametrize("target", ["panel", "policy"])
def test_checksum_mismatch_is_rejected(tmp_path, ll_policy, target):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    extra = {"panel_sha": "0" * 64} if target == "panel" else {"policy_sha": "0" * 64}
    result = run_apply(panel, ll_policy / "policy.json", tmp_path / "out", **extra)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr


@pytest.mark.parametrize("floor", ["-1.6", True, None, float("nan"), float("inf")])
def test_apply_rejects_a_policy_floor_that_is_not_a_finite_number(tmp_path, ll_policy, floor):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    policy = read_json(ll_policy / "policy.json")
    policy["floor"] = floor
    path = tmp_path / "policy.json"
    path.write_text(json.dumps(policy))
    result = run_apply(panel, path, tmp_path / "out")
    assert result.returncode == 2
    assert "finite number" in result.stderr


def test_apply_rejects_a_policy_with_another_schema(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    policy = read_json(ll_policy / "policy.json")
    policy["schema"] = "wes_alt2_ll_score_policy.v2"
    path = tmp_path / "policy.json"
    path.write_text(json.dumps(policy))
    result = run_apply(panel, path, tmp_path / "out")
    assert result.returncode == 2
    assert "unexpected policy schema" in result.stderr


def test_apply_rejects_a_policy_with_another_method(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    policy = read_json(ll_policy / "policy.json")
    policy["method"] = "other_method"
    path = tmp_path / "policy.json"
    path.write_text(json.dumps(policy))
    result = run_apply(panel, path, tmp_path / "out")
    assert result.returncode == 2
    assert "unexpected policy method" in result.stderr


@pytest.mark.parametrize("field", ["panel", "input_sha256", "rows", "assessable_protected"])
def test_apply_rejects_a_policy_without_fit_metadata(tmp_path, ll_policy, field):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    policy = read_json(ll_policy / "policy.json")
    policy["fit"].pop(field)
    path = tmp_path / "policy.json"
    path.write_text(json.dumps(policy))
    result = run_apply(panel, path, tmp_path / "out")
    assert result.returncode == 2
    assert "policy fit metadata" in result.stderr


def test_apply_rejects_a_policy_fit_on_another_panel(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    policy = read_json(ll_policy / "policy.json")
    policy["fit"]["panel"] = "FD"
    path = tmp_path / "policy.json"
    path.write_text(json.dumps(policy))
    result = run_apply(panel, path, tmp_path / "out")
    assert result.returncode == 2
    assert "unexpected policy fit panel" in result.stderr


def test_apply_rejects_a_policy_with_an_invalid_input_hash(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    policy = read_json(ll_policy / "policy.json")
    policy["fit"]["input_sha256"] = "not-a-hash"
    path = tmp_path / "policy.json"
    path.write_text(json.dumps(policy))
    result = run_apply(panel, path, tmp_path / "out")
    assert result.returncode == 2
    assert "SHA-256 input hash" in result.stderr


def test_output_directory_must_be_fresh(tmp_path):
    panel = write_panel(tmp_path / "ll.json", "LL")
    outdir = tmp_path / "fit"
    outdir.mkdir()
    result = run_fit(panel, outdir)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr


def test_apply_writes_only_the_report(tmp_path, ll_policy):
    panel = write_panel(tmp_path / "fd.json", "FD", FD_ROWS)
    outdir = tmp_path / "fd"
    assert run_apply(panel, ll_policy / "policy.json", outdir).returncode == 0
    assert sorted(path.name for path in outdir.iterdir()) == ["report.json"]



def test_extreme_positive_reference_count_does_not_round_to_zero(tmp_path, ll_policy):
    rows = [*IL_ROWS, (("chr22", 10, "A", "G"), "dna", "proxy", 10.0, 10**18, 10**18 - 1)]
    panel = write_panel(tmp_path / "il.json", "IL", rows)
    outdir = tmp_path / "out"
    result = run_apply(panel, ll_policy / "policy.json", outdir)
    assert result.returncode == 0, result.stderr
    assert ["chr22", 10, "A", "G"] in read_json(outdir / "report.json")["modes"]["dna"]["proxy_removed_keys"]
