"""Exercise the fixed template and normal concordance audit at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_alt2_template_normal.py")

TUMOR = {"alt_templates": 3, "dual_mate_alt_templates": 2,
         "discordant_alt_mate_templates": 1}
NORMAL = {"usable_templates": 25, "alt_templates": 2, "conflicting_templates": 0}

# key -> (highconf, other_truth, corrected_alt2, baseline_pass, tumor, normal)
ROWS = {
    ("chr1", 100, "A", "T"): (False, False, True, True, TUMOR, NORMAL),
    ("chr1", 200, "C", "G"): (True, False, True, True,
                              {"alt_templates": 2, "dual_mate_alt_templates": 2,
                               "discordant_alt_mate_templates": 0},
                              {"usable_templates": 30, "alt_templates": 0,
                               "conflicting_templates": 0}),
    ("chr1", 300, "G", "A"): (False, False, True, False, None, None),
    ("chr1", 400, "T", "C"): (False, True, False, False, None, None),
    ("chr1", 500, "A", "C"): (False, False, True, True,
                              {"alt_templates": 0, "dual_mate_alt_templates": 0,
                               "discordant_alt_mate_templates": 0},
                              {"usable_templates": 30, "alt_templates": 0,
                               "conflicting_templates": 0}),
    ("chr1", 600, "C", "T"): (False, False, True, True,
                              {"alt_templates": 1, "dual_mate_alt_templates": 1,
                               "discordant_alt_mate_templates": 0},
                              {"usable_templates": 19, "alt_templates": 1,
                               "conflicting_templates": 0}),
    ("chr1", 700, "G", "T"): (False, False, True, True, None, None),
    ("chr1", 800, "A", "G"): (False, False, True, True,
                              {"alt_templates": 2, "dual_mate_alt_templates": 2,
                               "discordant_alt_mate_templates": 0},
                              {"usable_templates": 30, "alt_templates": 1,
                               "conflicting_templates": 0}),
}
IL_ROWS = {
    ("chr2", 100, "A", "G"): (False, False, True, True, TUMOR, NORMAL),
    ("chr2", 200, "T", "C"): (True, False, True, True,
                              {"alt_templates": 1, "dual_mate_alt_templates": 1,
                               "discordant_alt_mate_templates": 0},
                              {"usable_templates": 30, "alt_templates": 0,
                               "conflicting_templates": 0}),
}


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def row_of(spec):
    key, (highconf, other_truth, corrected, baseline, tumor, normal) = spec
    return {
        "key": list(key),
        "highconf": highconf,
        "other_truth": other_truth,
        "corrected_alt2": corrected,
        "baseline_pass": baseline,
        "tumor": tumor,
        "normal": normal,
    }


def ledger_bytes(panels=None):
    panels = panels if panels is not None else [
        {"panel": "LL", "mode": "dna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "LL", "mode": "dna_rna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "IL", "mode": "dna", "rows": [row_of(spec) for spec in IL_ROWS.items()]},
    ]
    return json.dumps({"reference": "GRCh38", "panels": panels},
                      indent=2, sort_keys=True).encode("utf-8")


def write_ledger(tmp_path, payload=None):
    path = tmp_path / "ledger.json"
    payload = ledger_bytes() if payload is None else payload
    path.write_bytes(payload)
    return path, digest(payload)


def invoke(tmp_path, path, sha, outdir=None):
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--ledger",
            str(path),
            "--ledger-sha256",
            sha,
            "--outdir",
            str(outdir or (tmp_path / "out")),
        ],
        capture_output=True,
        text=True,
        check=False,
    )


def report_of(tmp_path, outdir=None):
    outdir = outdir or (tmp_path / "out")
    return json.loads((outdir / "report.json").read_text())


def test_reports_signals_removed_keys_and_gate(tmp_path):
    path, sha = write_ledger(tmp_path)
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 0, result.stderr
    report = report_of(tmp_path)
    assert report["schema"] == "wes_alt2_template_normal_audit.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["ledger"]["sha256"] == sha
    assert report["implementation"]["script_sha256"] == digest(
        SCRIPT.read_bytes())
    assert report["scope"]["training_authorized"] is False

    panel = report["panels"]["LL/dna"]
    rows = {tuple(row["key"]): row for row in panel["rows"]}
    assert len(rows) == len(ROWS)
    assert rows[("chr1", 100, "A", "T")]["signals"]["primary"] == "positive"
    assert rows[("chr1", 200, "C", "G")]["signals"]["primary"] == "negative"
    assert rows[("chr1", 300, "G", "A")]["in_scope"] is False
    assert rows[("chr1", 300, "G", "A")]["tumor"] is None
    assert rows[("chr1", 300, "G", "A")]["signals"]["primary"] == "out_of_scope"
    assert rows[("chr1", 400, "T", "C")]["groups"] == []
    # a measured zero without mate opportunity leaves the tumor unresolved
    assert rows[("chr1", 500, "A", "C")]["signals"]["tumor"] == "unresolved"
    assert rows[("chr1", 500, "A", "C")]["signals"]["primary"] == "unresolved"
    # a shallow normal is unresolved even with an ALT-bearing template
    assert rows[("chr1", 600, "C", "T")]["signals"]["normal"] == "unresolved"
    assert rows[("chr1", 600, "C", "T")]["signals"]["primary"] == "unresolved"
    # null evidence is unavailable, never a measured zero
    assert rows[("chr1", 700, "G", "T")]["signals"]["normal"] == "unavailable"
    assert rows[("chr1", 700, "G", "T")]["signals"]["tumor"] == "unavailable"

    primary = panel["arms"]["primary"]
    assert primary["removed_keys"] == [["chr1", 100, "A", "T"]]
    assert primary["removed_by_group"]["corrected_alt2_fp_proxy"] == 1
    assert primary["removed_by_group"]["corrected_alt2_highconf"] == 0
    gate = primary["gate"]
    assert gate["status"] == "favorable"
    assert gate["baseline_corrected_alt2_fp_proxy"] == 5
    assert gate["removed_corrected_alt2_fp_proxy"] == 1
    assert gate["remaining_corrected_alt2_fp_proxy"] == 4
    assert gate["protected_highconf_losses"] == 0
    assert panel["groups"]["corrected_alt2_highconf"]["rows"] == 1
    assert panel["groups"]["corrected_alt2_fp_proxy"]["rows"] == 6
    assert panel["groups"]["all_fp_proxy"]["rows"] == 6
    assert panel["groups"]["highconf"]["rows"] == 1

    # component controls use their own signal alone
    assert panel["arms"]["normal_only"]["removed_keys"] == [
        ["chr1", 100, "A", "T"], ["chr1", 800, "A", "G"]]
    assert panel["arms"]["tumor_only"]["removed_keys"] == [
        ["chr1", 100, "A", "T"]]
    assert report["overall"]["primary"]["status"] == "favorable"
    assert report["overall"]["primary"]["panels"]["LL/dna"] == "favorable"


def test_protected_highconf_loss_is_reported_exactly(tmp_path):
    panels = [
        {"panel": "LL", "mode": "dna", "rows": [
            row_of(spec) for spec in ROWS.items()
        ]},
        {"panel": "LL", "mode": "dna_rna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "IL", "mode": "dna", "rows": [row_of(spec) for spec in IL_ROWS.items()]},
    ]
    rows = panels[0]["rows"]
    for row in rows:
        if row["key"] == ["chr1", 200, "C", "G"]:
            row["tumor"] = {"alt_templates": 2, "dual_mate_alt_templates": 2,
                            "discordant_alt_mate_templates": 1}
            row["normal"] = {"usable_templates": 25, "alt_templates": 2,
                             "conflicting_templates": 0}
    for panel in panels[1:]:
        for row in panel["rows"]:
            if row["key"] == ["chr1", 200, "C", "G"]:
                row["tumor"] = {"alt_templates": 2,
                                "dual_mate_alt_templates": 2,
                                "discordant_alt_mate_templates": 1}
                row["normal"] = {"usable_templates": 25, "alt_templates": 2,
                                 "conflicting_templates": 0}
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 0, result.stderr
    gate = report_of(tmp_path)["panels"]["LL/dna"]["arms"]["primary"]["gate"]
    assert gate["protected_highconf_losses"] == 1
    assert gate["status"] == "unfavorable"
    assert "protected_highconf_loss" in gate["reasons"]


def test_rejects_invalid_counts_and_evidence_scope(tmp_path):
    broken = {
        "alt_templates": 1, "dual_mate_alt_templates": 1,
        "discordant_alt_mate_templates": 2,
    }
    panels = [
        {"panel": "LL", "mode": "dna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "LL", "mode": "dna_rna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "IL", "mode": "dna", "rows": [row_of(spec) for spec in IL_ROWS.items()]},
    ]
    panels[0]["rows"][0]["tumor"] = broken
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "0 <= discordant <= dual <= alt" in result.stderr
    assert not (tmp_path / "out").exists()

    panels[0]["rows"][0]["tumor"] = TUMOR
    panels[0]["rows"][2]["tumor"] = TUMOR
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "outside baseline PASS corrected ALT2" in result.stderr


def test_rejects_missing_panels_conflicting_truth_and_bad_booleans(tmp_path):
    path, sha = write_ledger(tmp_path, ledger_bytes([
        {"panel": "LL", "mode": "dna", "rows": [row_of(spec) for spec in ROWS.items()]},
    ]))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "expected exactly the panels" in result.stderr

    panels = [
        {"panel": "LL", "mode": "dna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "LL", "mode": "dna_rna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "IL", "mode": "dna", "rows": [row_of(spec) for spec in IL_ROWS.items()]},
    ]
    panels[0]["rows"][0]["highconf"] = True
    panels[0]["rows"][0]["other_truth"] = True
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "conflicting truth flags" in result.stderr

    panels[0]["rows"][0]["highconf"] = "yes"
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "strict boolean" in result.stderr


def test_rejects_ll_panels_that_disagree_on_keys_truth_or_shared_evidence(tmp_path):
    panels = [
        {"panel": "LL", "mode": "dna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "LL", "mode": "dna_rna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "IL", "mode": "dna", "rows": [row_of(spec) for spec in IL_ROWS.items()]},
    ]
    panels[1]["rows"] = panels[1]["rows"][:-1]
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "do not agree on the exact allele keys" in result.stderr

    panels = [
        {"panel": "LL", "mode": "dna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "LL", "mode": "dna_rna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "IL", "mode": "dna", "rows": [row_of(spec) for spec in IL_ROWS.items()]},
    ]
    panels[1]["rows"][0]["normal"] = {"usable_templates": 25, "alt_templates": 1,
                                      "conflicting_templates": 0}
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "shared normal evidence disagrees" in result.stderr


def test_binds_ledger_hash_and_publishes_atomically(tmp_path):
    path, sha = write_ledger(tmp_path)
    result = invoke(tmp_path, path, "0" * 64)
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr
    assert not (tmp_path / "out").exists()

    result = invoke(tmp_path, path, sha)
    assert result.returncode == 0, result.stderr
    outdir = tmp_path / "out"
    assert sorted(item.name for item in outdir.iterdir()) == ["report.json"]

    # a second publication into the same directory is refused
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr


def test_keeps_unresolved_rows_in_the_report(tmp_path):
    path, sha = write_ledger(tmp_path)
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 0, result.stderr
    panel = report_of(tmp_path)["panels"]["LL/dna"]
    states = panel["arms"]["primary"]["state_counts"]
    assert states["unresolved"] == 2
    assert states["unavailable"] == 1
    assert states["out_of_scope"] == 2
    assert states["positive"] == 1
    assert states["negative"] == 2
    assert len(panel["rows"]) == len(ROWS)


@pytest.mark.parametrize("missing", ["tumor", "normal"])
def test_requires_both_evidence_objects(tmp_path, missing):
    panels = [
        {"panel": "LL", "mode": "dna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "LL", "mode": "dna_rna", "rows": [row_of(spec) for spec in ROWS.items()]},
        {"panel": "IL", "mode": "dna", "rows": [row_of(spec) for spec in IL_ROWS.items()]},
    ]
    for row in panels[0]["rows"]:
        row.pop(missing)
    path, sha = write_ledger(tmp_path, ledger_bytes(panels))
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert f"missing required row field {missing}" in result.stderr


def test_normal_signal_requires_one_unconflicted_template_at_coverage_floor(tmp_path):
    ledger = json.loads(ledger_bytes())
    for panel in ledger["panels"][:2]:
        first = panel["rows"][0]
        first["normal"] = {
            "usable_templates": 20, "alt_templates": 2, "conflicting_templates": 1
        }
    path, sha = write_ledger(tmp_path, json.dumps(ledger).encode())
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 0, result.stderr
    rows = report_of(tmp_path)["panels"]["LL/dna"]["rows"]
    assert rows[0]["signals"]["normal"] == "positive"


def test_shared_ll_tumor_evidence_cannot_differ_or_be_missing(tmp_path):
    ledger = json.loads(ledger_bytes())
    ledger["panels"][1]["rows"][0]["tumor"] = None
    path, sha = write_ledger(tmp_path, json.dumps(ledger).encode())
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 2
    assert "shared tumor evidence disagrees" in result.stderr


def test_no_baseline_protected_calls_is_inconclusive(tmp_path):
    ledger = json.loads(ledger_bytes())
    for row in ledger["panels"][2]["rows"]:
        row.update(baseline_pass=False, tumor=None, normal=None)
    path, sha = write_ledger(tmp_path, json.dumps(ledger).encode())
    result = invoke(tmp_path, path, sha)
    assert result.returncode == 0, result.stderr
    body = report_of(tmp_path)["panels"]["IL/dna"]
    assert body["arms"]["primary"]["gate"]["status"] == "inconclusive"
