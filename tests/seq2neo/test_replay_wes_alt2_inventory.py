"""Exercise the WES ALT2 inventory CLI and its published artifacts."""

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

CLI = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/replay_wes_alt2_inventory.py"
ANNOTATED = "precap_native_alt2.annotated.tsv.gz"
CANDIDATES = "candidate_keys.tsv.gz"
MEASURED = "PRJNA298330_3942"
UNMEASURED = "PRJNA298376_4060"


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value), encoding="utf-8")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_replay(tmp_path, *, input_sample=MEASURED, include_candidate=True):
    trial = tmp_path / "trial"
    release = tmp_path / "release"
    release.mkdir()
    reference_sha256 = "a" * 64
    header = (
        "sample_id", "chrom", "pos", "ref", "alt", "precap_td_depth", "precap_td_alt",
        "precap_td_vaf", "precap_nd_depth", "precap_nd_alt", "normal_evidence_tier",
        "rna_state", "gnomad_af", "cosmic_count",
    )
    samples = []
    for sample, rows in (
        (MEASURED, [
            (input_sample, "chr2", 150, "A", "C", 17, 2, .1176, 22, 0, "normal_supportive", "", "", 0),
            (MEASURED, "chr2", 150, "A", "G", 22, 2, .0909, 25, 0, "normal_weak", "", "", 0),
            (MEASURED, "chr2", 160, "G", "T", 45, 2, .0444, 25, 0, "normal_weak", "", "", 0),
            (MEASURED, "chr2", 170, "G", "T", 25, 2, .08, 10, 0, "normal_uninformative", "", "", 0),
            (MEASURED, "chr2", 180, "G", "T", 25, 2, .08, 0, 0, "normal_uninformative", "", "", 0),
            (MEASURED, "chr1", 200, "G", "T", 25, 2, .08, 25, 0, "normal_supportive", "", "", 0),
        ]),
        (UNMEASURED, [
            (UNMEASURED, "chr2", 150, "A", "C", 22, 2, .0909, 22, 0, "normal_weak", "", "", 0),
            (UNMEASURED, "chr2", 250, "A", "T", 22, 2, .0909, 22, 0, "normal_weak", "rna_observed_alt", "", 0),
        ]),
    ):
        directory = trial / "candidates" / sample
        annotated = write_tsv(directory / ANNOTATED, header, rows)
        candidate = None
        if sample == MEASURED:
            candidate = write_tsv(
                directory / CANDIDATES, ("sample_id", "CHROM", "POS", "REF", "ALT", "variant_type", "td_alt"),
                [(sample, "chr2", 150, "A", "C", "SNV", 2), (sample, "chr2", 160, "G", "T", "SNV", 4)],
            )
            if not include_candidate:
                (directory / CANDIDATES).unlink()
        samples.append({"sample_id": sample, "annotated_sha256": annotated, "candidate_sha256": candidate})
    provenance = write_json(trial / "provenance.json", {
        "reference_fasta": {"sha256": reference_sha256},
        "trial_samples": [MEASURED],
    })
    pool_hashes = {}
    for name, ids in (("train_pool", [MEASURED, UNMEASURED]), ("reserved", [])):
        pool_hashes[name] = write_json(release / f"{name}.review.json", {
            "schema_version": 1,
            "samples": [{"sample_id": sample, "sample_pool": name} for sample in ids],
        })
    manifest = tmp_path / "manifest.json"
    write_json(manifest, {
        "schema": "wes_alt2_inventory_inputs.v1",
        "reference_build": "GRCh38",
        "reference_sha256": reference_sha256,
        "provenance_sha256": provenance,
        "pool_sha256": pool_hashes,
        "samples": samples,
        "expected": {"screened_rows": 4, "both_alt2": 1, "both_alt2_below_dp20": 1},
    })
    outdir = tmp_path / "inventory"
    result = subprocess.run(
        [sys.executable, str(CLI), "--trial-root", str(trial), "--release-root", str(release),
         "--manifest", str(manifest), "--outdir", str(outdir)],
        text=True, capture_output=True, check=False,
    )
    return result, outdir


def test_inventory_distinguishes_exact_alleles_and_preserves_missing_stream(tmp_path):
    result, outdir = run_replay(tmp_path)
    assert result.returncode == 0, result.stderr
    with gzip.open(outdir / "inventory.tsv.gz", "rt") as stream:
        rows = {
            (row["sample_id"], row["CHROM"], row["POS"], row["REF"], row["ALT"]): row
            for row in csv.DictReader(stream, delimiter="\t")
        }
    assert {
        key: (row["candidate_membership"], row["alt_agreement"], row["candidate_td_alt"])
        for key, row in rows.items()
    } == {
        (MEASURED, "chr2", "150", "A", "C"): ("exact_match", "both_alt2", "2"),
        (MEASURED, "chr2", "150", "A", "G"): ("known_miss", "unmeasured", ""),
        (MEASURED, "chr2", "160", "G", "T"): ("exact_match", "discordant", "4"),
        (UNMEASURED, "chr2", "150", "A", "C"): ("unknown", "unmeasured", ""),
    }
    assert {row["admission"] for row in rows.values()} == {"unassessed"}
    with gzip.open(outdir / "normal_uninformative.tsv.gz", "rt") as stream:
        sensitivity = list(csv.DictReader(stream, delimiter="\t"))
    assert [(row["POS"], row["screen_eligibility"]) for row in sensitivity] == [("170", "normal_uninformative")]
    summary = json.loads((outdir / "summary.json").read_text())
    assert summary["primary"]["by_depth"]["17_19"]["both_alt2"] == 1
    assert summary["primary"]["by_sample"][MEASURED]["by_depth"]["ge40"]["discordant"] == 1
    assert summary["primary"]["by_project"]["PRJNA298376"]["by_depth"]["20_39"]["unknown"] == 1
    assert summary["primary"]["by_project"]["PRJNA298330"]["total"]["known_miss"] == 1
    receipt = json.loads((outdir / "receipt.json").read_text())
    assert receipt["reconciliation"] == {
        "screened_rows": 4, "both_alt2": 1, "both_alt2_below_dp20": 1,
    }
    assert receipt["outputs"]["inventory.tsv.gz"] == {
        "rows": 4, "sha256": hashlib.sha256((outdir / "inventory.tsv.gz").read_bytes()).hexdigest(),
    }


def test_inventory_rejects_declared_stream_when_file_is_absent(tmp_path):
    result, outdir = run_replay(tmp_path, include_candidate=False)
    assert result.returncode == 1
    assert CANDIDATES in result.stderr
    assert not outdir.exists()


def test_inventory_rejects_wrong_sample_in_precap_export(tmp_path):
    result, outdir = run_replay(tmp_path, input_sample=UNMEASURED)
    assert result.returncode == 1
    assert "sample identity" in result.stderr
    assert not outdir.exists()
