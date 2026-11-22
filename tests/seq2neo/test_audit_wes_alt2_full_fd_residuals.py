"""Exercise the full FD corrected-ALT2 residual audit at its CLI boundary."""

import ast
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/audit_wes_alt2_full_fd_residuals.py"
FROZEN_HEAD = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/replay_wes_alt2_frozen_head.py"
EVIDENCE_COLUMNS = (
    "CHROM", "POS", "REF", "ALT", "highconf_truth", "other_truth",
    "dna_called", "dna_rna_called", "dna_discovered", "dna_rna_discovered",
    "tumor_before_alt", "tumor_after_alt", "normal_depth", "normal_alt",
)
WGS_COLUMNS = ("CHROM", "POS", "REF", "ALT", "library", "normal_depth", "normal_alt")

# (chrom, pos, highconf, other, dna_called, dna_rna_called, after, depth, alt)
ROWS = [
    ("chr1", 10, 1, 0, 1, 1, 2, 30, 0),    # A: retained HighConf truth
    ("chr1", 20, 0, 0, 1, 1, 2, 25, 3),    # B: removed proxy, flagged in both normals
    ("chr1", 30, 0, 0, 1, 1, 2, 15, 0),    # C: retained proxy
    ("chr1", 40, 0, 1, 1, 1, 2, 30, 0),    # D: other publisher tier, excluded
    ("chr1", 50, 0, 0, 1, 0, 2, "", ""),   # E: DNA-only proxy with unavailable FD normal
    ("chr1", 60, 1, 0, 0, 1, 2, 40, 1),    # F: RNA-only HighConf truth
    ("chr1", 70, 1, 0, 1, 1, 3, 30, 0),    # X: outside the corrected-ALT2 population
]
WGS = {
    (10,): (("IL", 30, 2), ("NS", 25, 1)),
    (20,): (("IL", 40, 3), ("NS", 35, 2)),
    (30,): (("IL", 25, 0), ("NS", 22, 0)),
    (50,): (("IL", 30, 2), ("NS", "", "")),
    (60,): (("IL", 30, 2), ("NS", 30, 2)),
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_evidence(path, rows=None):
    rows = ROWS if rows is None else rows
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(EVIDENCE_COLUMNS)
        for chrom, pos, highconf, other, dna, dna_rna, after, depth, alt in rows:
            writer.writerow((chrom, pos, "A", "G", highconf, other, dna, dna_rna, dna, dna_rna,
                             10, after, depth, alt))
    return path


def write_wgs(path, rows=None):
    rows = WGS if rows is None else rows
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(WGS_COLUMNS)
        for (pos,), libraries in rows.items():
            for library, depth, alt in libraries:
                writer.writerow(("chr1", pos, "A", "G", library, depth, alt))
    return path


def write_report(path, evidence, *, removed_dna=None, removed_rna=None,
                 constrained_dna=None, constrained_rna=None, baseline=None):
    removed_dna = [["chr1", 20, "A", "G"]] if removed_dna is None else removed_dna
    removed_rna = [["chr1", 20, "A", "G"]] if removed_rna is None else removed_rna
    baseline = baseline or {"dna": {"tp": 1, "fp": 3, "indeterminate": 1},
                            "dna_rna": {"tp": 2, "fp": 2, "indeterminate": 1}}
    constrained_dna = constrained_dna or {"tp": 1, "fp": 2, "indeterminate": 1}
    constrained_rna = constrained_rna or {"tp": 2, "fp": 1, "indeterminate": 1}
    report = {
        "schema": "wes_alt2_full_fd_replay.v1",
        "reference": "GRCh38",
        "evidence_rows": len(ROWS),
        "outputs": {"evidence.tsv": {"sha256": digest(evidence), "rows": len(ROWS)}},
        "modes": {
            mode: {
                "baseline": {"corrected_alt2": baseline[mode]},
                "constrained_corrected_alt2_only": {
                    "corrected_alt2": constrained_dna if mode == "dna" else constrained_rna,
                    "removed_fp": removed_dna if mode == "dna" else removed_rna,
                    "lost_truth": [],
                    "removed_indeterminate": [],
                },
            }
            for mode in ("dna", "dna_rna")
        },
    }
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def inputs(tmp_path):
    evidence = write_evidence(tmp_path / "evidence.tsv")
    wgs = write_wgs(tmp_path / "wgs.tsv")
    report = write_report(tmp_path / "report.json", evidence)
    return evidence, report, wgs


def invoke(tmp_path, inputs, *, outdir=None, evidence_sha=None, report_sha=None, wgs_sha=None):
    evidence, report, wgs = inputs
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--evidence", str(evidence), "--evidence-sha256", evidence_sha or digest(evidence),
         "--report", str(report), "--report-sha256", report_sha or digest(report),
         "--wgs", str(wgs), "--wgs-sha256", wgs_sha or digest(wgs),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def test_audit_reconciles_counts_and_partitions_the_population(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    assert report["reference"] == "GRCh38"
    assert report["evidence_rows"] == len(ROWS)
    assert report["outputs"]["evidence.tsv"]["sha256"] == digest(inputs[0])
    assert report["inputs"]["wgs"]["sha256"] == digest(inputs[2])
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)

    union = report["scopes"]["union"]
    assert union["rows"] == 6
    assert union["removed_proxy"]["rows"] == 1
    assert union["removed_proxy"]["keys"] == [["chr1", 20, "A", "G"]]
    assert union["retained_proxy"]["rows"] == 2
    assert union["highconf"]["rows"] == 2
    assert union["removed_proxy"]["fd_states"]["covered_positive"] == 1
    assert union["removed_proxy"]["wgs_states"]["both_flagged"] == 1
    assert union["removed_proxy"]["both_flagged_keys"] == [["chr1", 20, "A", "G"]]
    assert union["removed_proxy"]["paired_counts"]["covered_positive|both_flagged"] == 1

    assert report["scopes"]["dna"]["rows"] == 5
    assert report["scopes"]["dna_rna"]["rows"] == 5
    assert report["scopes"]["dna"]["highconf"]["rows"] == 1
    assert report["scopes"]["dna_rna"]["highconf"]["rows"] == 2

    assert report["other_tier_excluded"]["dna"]["rows"] == 1
    assert report["other_tier_excluded"]["dna"]["keys"] == [["chr1", 40, "A", "G"]]
    assert report["other_tier_excluded"]["dna_rna"]["rows"] == 1
    for mode in ("dna", "dna_rna"):
        assert report["reconciliation"][mode]["counts_match"] is True
    assert report["shared_calls"] == {"rows": 5, "dispositions_consistent": True}


def test_zero_and_unavailable_observations_stay_distinct(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    retained = report["scopes"]["union"]["retained_proxy"]
    # chr1:30 has an observed zero-ALT FD normal; chr1:50 has no FD normal at all.
    assert retained["fd_states"]["shallow_zero"] == 1
    assert retained["fd_states"]["unobserved"] == 1
    assert report["scopes"]["union"]["highconf"]["fd_states"]["covered_zero"] == 1
    assert report["scopes"]["union"]["highconf"]["fd_states"]["covered_positive"] == 1
    # chr1:30 is assessed with neither normal flagged, chr1:50 is flagged in one normal only.
    assert retained["wgs_states"]["both_assessed_with_neither_flagged"] == 1
    assert retained["wgs_states"]["one_flagged_with_other_unassessed"] == 1


@pytest.mark.parametrize("target", ["evidence", "report", "wgs"])
def test_checksum_mismatch_is_rejected(tmp_path, inputs, target):
    result = invoke(tmp_path, inputs, **{f"{target}_sha": "0" * 64})
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr


@pytest.mark.parametrize("observations", [(), WGS[(50,)][:1]])
def test_missing_wgs_library_pair_is_rejected(tmp_path, inputs, observations):
    evidence, report, wgs = inputs
    write_wgs(wgs, {**WGS, (50,): observations})
    result = invoke(tmp_path, (evidence, report, wgs))
    assert result.returncode == 2
    assert "WGS observations" in result.stderr


def test_duplicate_wgs_library_pair_is_rejected(tmp_path, inputs):
    evidence, report, wgs = inputs
    write_wgs(wgs, {**WGS, (20,): (("IL", 40, 3), ("NS", 35, 2), ("IL", 40, 3))})
    result = invoke(tmp_path, (evidence, report, wgs))
    assert result.returncode == 2
    assert "duplicate WGS observation" in result.stderr


@pytest.mark.parametrize("position", [40, 70])
def test_wgs_observations_outside_the_audited_population_are_rejected(tmp_path, inputs, position):
    evidence, report, wgs = inputs
    write_wgs(wgs, {**WGS, (position,): (("IL", 30, 2), ("NS", 30, 2))})
    result = invoke(tmp_path, (evidence, report, wgs))
    assert result.returncode == 2
    assert "outside the audited population" in result.stderr


def test_contradictory_shared_dispositions_are_rejected(tmp_path, inputs):
    evidence, report, wgs = inputs
    write_report(report, evidence, removed_rna=[], constrained_rna={"tp": 2, "fp": 2, "indeterminate": 1})
    result = invoke(tmp_path, (evidence, report, wgs))
    assert result.returncode == 2
    assert "contradictory shared head dispositions" in result.stderr


def test_out_of_bin_removed_key_is_rejected_even_when_counts_match(tmp_path, inputs):
    evidence, report, wgs = inputs
    data = json.loads(report.read_text())
    data["modes"]["dna"]["constrained_corrected_alt2_only"]["lost_truth"].append(["chr1", 70, "A", "G"])
    report.write_text(json.dumps(data))
    result = invoke(tmp_path, (evidence, report, wgs))
    assert result.returncode == 2
    assert "removals are outside" in result.stderr


def test_report_counts_must_reconcile_with_the_evidence(tmp_path, inputs):
    evidence, report, wgs = inputs
    write_report(report, evidence, baseline={"dna": {"tp": 1, "fp": 9, "indeterminate": 1},
                                             "dna_rna": {"tp": 2, "fp": 2, "indeterminate": 1}})
    result = invoke(tmp_path, (evidence, report, wgs))
    assert result.returncode == 2
    assert "corrected-ALT2 counts disagree" in result.stderr


def test_evidence_must_match_the_bound_report_digest(tmp_path, inputs):
    evidence, report, wgs = inputs
    # Same alleles in a different order: the bytes change, the bound digest does not.
    write_evidence(evidence, list(reversed(ROWS)))
    result = invoke(tmp_path, (evidence, report, wgs))
    assert result.returncode == 2
    assert "differs from the bound evaluation report" in result.stderr


def test_output_directory_must_be_fresh(tmp_path, inputs):
    outdir = tmp_path / "out"
    outdir.mkdir()
    result = invoke(tmp_path, inputs, outdir=outdir)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr


def literal_tuple(source, name):
    tree = ast.parse(source.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name) and node.targets[0].id == name:
            return ast.literal_eval(node.value)
    raise AssertionError(f"{source.name} does not define {name}")


def test_frozen_evidence_header_matches_the_frozen_head():
    coverage = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/replay_wes_alt2_normal_coverage.py"
    expected = (*literal_tuple(coverage, "ALLELE_COLUMNS"), *literal_tuple(FROZEN_HEAD, "FLAGS"),
                *literal_tuple(FROZEN_HEAD, "COUNTS"))
    audited = (*literal_tuple(SCRIPT, "ALLELE_COLUMNS"), *literal_tuple(SCRIPT, "FLAGS"),
               *literal_tuple(SCRIPT, "COUNTS"))
    assert audited == expected
    assert expected == EVIDENCE_COLUMNS
