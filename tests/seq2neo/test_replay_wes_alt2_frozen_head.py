import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("torch")
SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/replay_wes_alt2_frozen_head.py"
COLUMNS = (
    "CHROM", "POS", "REF", "ALT", "highconf_truth", "other_truth",
    "dna_called", "dna_rna_called", "dna_discovered", "dna_rna_discovered",
    "tumor_before_alt", "tumor_after_alt", "normal_depth", "normal_alt",
)


def write_inputs(path, rows=None):
    if rows is None:
        rows = [
            # A benign zero-ALT normal and a non-target call are both retained.
            (1, 1, 0, 1, 1, 1, 1, 2, 2, 125, 0),
            (2, 1, 0, 1, 1, 1, 1, 0, 0, 20, 0),
            # Head removes this target proxy at depth below the native rule.
            (3, 0, 0, 1, 1, 1, 1, 2, 2, 10, 2),
            # Removed in both interventions, but counted as indeterminate.
            (4, 0, 1, 1, 1, 1, 1, 2, 2, 30, 4),
            # Keep this target when its normal is unavailable.
            (5, 0, 0, 1, 1, 1, 1, 2, 2, "", ""),
            # Undiscovered truth with independent target support belongs in FN.
            (6, 1, 0, 0, 0, 0, 0, 2, 2, "", ""),
            (7, 1, 0, 0, 0, 0, 0, "", "", "", ""),
        ]
    evidence, head = path / "evidence.tsv", path / "head.json"
    with evidence.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(COLUMNS)
        writer.writerows(("chr1", row[0], "A", "C", *row[1:]) for row in rows)
    # Zero evidence is exactly the threshold and must survive.
    head.write_text(json.dumps({"coef": [0, 0, -1], "mean": [0, 0, 0], "scale": [1, 1, 1],
                                "bias": 0, "threshold": 0}))
    return evidence, head


def invoke(tmp_path, evidence, head, *, evidence_digest=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT), "--evidence", str(evidence), "--head", str(head),
         "--evidence-sha256", evidence_digest or hashlib.sha256(evidence.read_bytes()).hexdigest(),
         "--head-sha256", hashlib.sha256(head.read_bytes()).hexdigest(), "--outdir", str(tmp_path / "out")],
        check=False, capture_output=True, text=True,
    )


def test_exact_retention_gate_missing_and_indeterminate(tmp_path):
    evidence, head = write_inputs(tmp_path)
    result = invoke(tmp_path, evidence, head)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    assert report["technical_pass"] is True
    for mode in ("dna", "dna_rna"):
        outcome = report["modes"][mode]
        assert outcome["candidate_missing_truth"] == [["chr1", 6, "A", "C"], ["chr1", 7, "A", "C"]]
        assert outcome["baseline"]["all"] == {"tp": 2, "fp": 2, "fn": 2, "indeterminate": 1}
        assert outcome["native_normal"]["corrected_alt2"]["fp"] == 2
        head_arm = outcome["constrained_corrected_alt2_only"]
        assert head_arm["all"] == {"tp": 2, "fp": 1, "fn": 2, "indeterminate": 0}
        assert head_arm["corrected_alt2"] == {"tp": 1, "fp": 1, "fn": 1, "indeterminate": 0}
        assert head_arm["removed_fp"] == [["chr1", 3, "A", "C"]]
        assert head_arm["lost_truth"] == []


def test_one_mode_truth_loss_blocks_technical_pass(tmp_path):
    rows = [
        (1, 1, 0, 1, 1, 1, 1, 2, 2, 40, 0),
        (2, 1, 0, 0, 1, 1, 1, 2, 2, 10, 2),
        (3, 0, 0, 1, 1, 1, 1, 2, 2, 10, 2),
        (4, 0, 0, 1, 1, 1, 1, "", "", 20, 2),
    ]
    evidence, head = write_inputs(tmp_path, rows)
    result = invoke(tmp_path, evidence, head)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    assert report["technical_pass"] is False
    assert report["modes"]["dna"]["technical_pass"] is True
    assert report["modes"]["dna_rna"]["technical_pass"] is False
    outcome = report["modes"]["dna_rna"]
    assert outcome["constrained_corrected_alt2_only"]["lost_truth"] == [["chr1", 2, "A", "C"]]
    assert outcome["constrained_corrected_alt2_only"]["all"]["fp"] == 1
    assert outcome["native_normal"]["all"]["fp"] == 1


@pytest.mark.parametrize("corruption", ["checksum", "truth", "discovery", "nullable"])
def test_invalid_assay_evidence_cannot_publish(tmp_path, corruption):
    row = [1, 1, 0, 1, 1, 1, 1, 2, 2, 20, 0]
    if corruption == "truth":
        row[2] = 1
    if corruption == "discovery":
        row[5] = 0
    if corruption == "nullable":
        row[8] = ""
    evidence, head = write_inputs(tmp_path, [row])
    result = invoke(tmp_path, evidence, head, evidence_digest="0" * 64 if corruption == "checksum" else None)
    assert result.returncode == 2, result.stderr
    assert not (tmp_path / "out").exists()
