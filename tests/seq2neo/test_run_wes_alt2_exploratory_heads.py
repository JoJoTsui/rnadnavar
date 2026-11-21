import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/run_wes_alt2_exploratory_heads.py"
ALLELE = ("CHROM", "POS", "REF", "ALT")
EVIDENCE = ("tumor_before_alt", "tumor_after_alt", "normal_depth", "normal_alt")
COHORT = ("sample_id", "patient_id", "role", *ALLELE, "workflow_class", *EVIDENCE)
ARCHIVE = (*ALLELE, "publisher_truth", "highconf_truth", "dna_called", "dna_rna_called", *EVIDENCE)


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(rows)


@pytest.fixture
def study(tmp_path):
    pytest.importorskip("torch")
    # The CLI needs the optimization checkout's active virtualenv. Expose the
    # same interpreter in this fixture checkout without loading deployed data.
    root = tmp_path / "optimization"
    root.mkdir()
    (root / ".venv").symlink_to(sys.prefix, target_is_directory=True)
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    subprocess.run(["git", "-C", str(root), "-c", "user.email=test@example.com", "-c", "user.name=Test",
                    "commit", "--allow-empty", "-qm", "fixture"], check=True)
    cohort, archive = tmp_path / "cohort.tsv", tmp_path / "archive.tsv"
    rows = [
        (f"sample-{i}", f"patient-{i}", role, "chr1", i * 10 + offset, "A", "C", label, *reads)
        for i, role in enumerate(("fit", "calibration", "held"), 1)
        for offset, label, reads in ((0, 2, (5, 5, "", "")), (1, 0, (1, 1, 20, 2)))
    ]
    write_tsv(cohort, COHORT, rows)
    write_tsv(archive, ARCHIVE, [
        ("chr1", 101, "A", "C", 1, 1, 1, 0, 5, 5, "", ""),
        ("chr1", 102, "G", "T", 1, 0, 0, 0, 2, 2, 15, 0),
        ("chr1", 103, "A", "G", 0, 0, 1, 1, 1, 1, 20, 2),
        ("chr1", 104, "A", "G", 0, 0, 0, 1, 5, 5, "", ""),
    ])
    return {"root": root, "cohort": cohort, "archive": archive, "rows": rows, "outdir": tmp_path / "run"}


def invoke(study, *, supplied_cohort_sha=None):
    args = [sys.executable, str(SCRIPT)]
    for field in ("cohort", "archive"):
        source = study[field]
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        if field == "cohort" and supplied_cohort_sha is not None:
            digest = supplied_cohort_sha
        args += [f"--{field}", str(source), f"--{field}-sha256", digest]
    args += ["--optimization-root", str(study["root"]), "--outdir", str(study["outdir"])]
    return subprocess.run(args, capture_output=True, text=True, check=False)


def test_locked_threshold_retains_equal_scores_and_replay_only_filters_calls(study):
    result = invoke(study)
    assert result.returncode == 0, result.stderr
    outdir = study["outdir"]
    report = json.loads((outdir / "report.json").read_text())
    assert report["primary_pilot_training_approved"] is False
    assert report["archive"]["truth_denominators"]["SNV"] == 2
    assert report["archive"]["truth_denominators"]["ALT2"] == 1
    assert report["archive"]["arms"]["dna"]["baseline"]["metrics"]["SNV"] == {"tp": 1, "fp": 1, "fn": 1}
    assert report["archive"]["arms"]["dna"]["raw"]["metrics"]["SNV"] == {"tp": 1, "fp": 0, "fn": 1}
    assert report["archive"]["arms"]["dna_rna"]["raw"]["metrics"]["SNV"] == {"tp": 0, "fp": 1, "fn": 2}
    assert report["archive"]["arms"]["dna"]["raw"]["lost_truth"] == []
    with (outdir / "scored.tsv").open() as stream:
        archive_rows = [r for r in csv.DictReader(stream, delimiter="\t") if r["frame"] == "archive"]
    score = {int(row["POS"]): row for row in archive_rows}
    assert len(score) == 4
    for name, head in report["heads"].items():
        assert float(score[101][f"{name}_logit"]) == head["threshold"]
    assert score[101]["normal_depth"] == ""
    assert score[102]["normal_alt"] == "0"


@pytest.mark.parametrize("bad_input, expected", [
    ("cross_role_patient", "multiple roles"),
    ("partial_normal", "depth and ALT"),
    ("invalid_digest", "SHA-256"),
])
def test_rejects_invalid_inputs_before_publication(study, bad_input, expected):
    digest = None
    rows = study["rows"]
    if bad_input == "cross_role_patient":
        row = rows[2]
        rows[2] = (row[0], rows[0][1], *row[2:])
    elif bad_input == "partial_normal":
        rows[0] = (*rows[0][:-2], "", 0)
    else:
        digest = "0" * 64
    write_tsv(study["cohort"], COHORT, rows)
    result = invoke(study, supplied_cohort_sha=digest)
    assert result.returncode == 2
    assert expected in result.stderr
    assert not study["outdir"].exists()
