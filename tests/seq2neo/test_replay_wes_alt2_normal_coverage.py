"""Archived evaluator replay through the public CLI."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/replay_wes_alt2_normal_coverage.py"
MEMBERSHIP = "entire_original_REF_span_before_normalization"


def binding(path):
    payload = path.read_bytes()
    return {"path": str(path), "size": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}


@pytest.fixture
def archive(tmp_path):
    def json_file(name, value):
        path = tmp_path / name
        path.write_text(json.dumps(value))
        return binding(path)

    def text_file(name, text):
        path = tmp_path / name
        path.write_text(text)
        return binding(path)

    def vcf(name, positions):
        return text_file(name, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(
            f"chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\n" for pos in positions
        ))

    def counts(name, header, pairs):
        path = tmp_path / name
        with path.open("w", newline="") as output:
            writer = csv.writer(output)
            writer.writerow(("CHROM", "POS", "REF", "ALT", *header))
            for pos, fields in pairs.items():
                writer.writerow(("chr1", pos, "A", "G", *fields))
        return binding(path)

    bed = text_file("frame.bed", "chr1\t0\t9\n")
    truth = vcf("truth.vcf", [1, 2, 6])
    reference = {"path": str(tmp_path / "GRCh38.fa")}
    protocol = json_file("prepared.json", {
        "schema": "seqc2.final_vcf_prepared.v1", "status": "COMPLETE",
        "territory": {"membership": MEMBERSHIP, "scoring": {"bases": 9}, "scoring_bed_sha256": bed["sha256"]},
        "truth": {"publisher_pass": {"vcf": truth, "membership_fixed_before_normalization": True}},
        "frozen_inputs": {"reference": reference},
    })
    tumor = counts("tumor.csv", ["tumor_dna_alt_count"], {n: (2 if n != 6 else 3,) for n in range(1, 8)})
    primary = counts("ll.csv", ["normal_dna_depth", "normal_dna_alt_count"], {
        1: (21, 0), 2: (None, None), 3: (21, 3), 4: (5, 2), 5: (21, 1), 7: (0, 0),
    })
    fd = counts("fd.csv", ["fd_normal_depth", "fd_normal_alt"], {
        1: (22, 3), 2: (21, 0), 3: (1, 0), 4: (20, 2), 5: (22, 3), 7: (1, 0),
    })
    il = counts("il.csv", ["il_normal_depth", "il_normal_alt"], {
        1: (22, 3), 2: (20, 2), 3: (20, 0), 4: (20, 2), 5: (22, 3), 7: (None, None),
    })
    receipt = {"reference": "GRCh38", "observations": 6, "primary_counts_sha256": primary["sha256"],
               "protocol_sha256": protocol["sha256"], "normal_binding": {"sampled_bam_sha256": "a" * 64}}
    fd_receipt = json_file("fd.json", {**receipt, "alternate_counts_sha256": fd["sha256"]})
    il_receipt = json_file("il.json", {**receipt, "counts_sha256": il["sha256"]})
    arms = {}
    for mode in ("dna", "dna-rna"):
        query = vcf(f"{mode}.vcf", [1, 2, 3, 4, 5, 7])
        features = text_file(f"{mode}.csv", "CHROM,POS,tag,REF,REF.truth,ALT,ALT.truth\n"
                             "chr1,1,TP,A,A,G,G\nchr1,2,TP,A,A,G,G\nchr1,3,FP,A,,G,\n"
                             "chr1,4,FP,A,,G,\nchr1,5,FP,A,,G,\nchr1,7,FP,A,,G,\nchr1,6,FN,,A,,G\n")
        full = {"tp": 2, "fp": 4, "fn": 1}
        alt2 = {"tp": 2, "fp": 4, "fn": 0}
        metrics = json_file(f"{mode}.metrics.json", {
            "status": "COMPLETE", "evaluator": "hap.py/som.py", "genotype_matching": False,
            "query_filter": "PASS_only", "membership": MEMBERSHIP, "scoring_bed_sha256": bed["sha256"],
            "query": {"vcf": query, "membership_fixed_before_normalization": True},
            "primary": {"SNV": {**full, "unk": 0, "ambi": 0}},
        })
        command = json_file(f"{mode}.command.json", {
            "status": "COMPLETE", "returncode": 0,
            "argv": ["som.py", "-N", truth["path"], query["path"], "-r", reference["path"]],
        })
        arms[mode] = {
            "baseline": {"SNV": full, "ALT2": alt2},
            "counterfactual": {"SNV": {"tp": 2, "fp": 3, "fn": 1}, "ALT2": {"tp": 2, "fp": 3, "fn": 0}},
            "inputs": {"features": features, "metrics": metrics, "query": query, "command": command},
        }
    document = json_file("archive.json", {
        "schema": "candidate_vcf.wes_alt2_matched_normal.v1", "scope": "development_only",
        "frame": {"bed": bed, "protocol": protocol, "publisher_pass": truth, "reference": reference},
        "callable_bases": 9, "corrected_ALT2_alleles": 6, "truth_denominators": {"SNV": 3, "ALT2": 2},
        "rule": {"minimum_normal_depth": 20, "minimum_normal_alt": 2},
        "evidence": {"tumor": {"inputs": {"evidence_counts": tumor}}, "normal": {"inputs": {"counts": primary}}},
        "arms": arms,
    })
    out = tmp_path / "out.json"
    argv = [sys.executable, str(SCRIPT), "--archive", document["path"], "--archive-sha256", document["sha256"],
            "--ll-counts", primary["path"], "--fd-counts", fd["path"], "--fd-receipt", fd_receipt["path"],
            "--il-counts", il["path"], "--il-receipt", il_receipt["path"], "--output", str(out)]
    return argv, out


def test_fallback_replays_archived_calls_with_fixed_truth_denominators(archive):
    argv, out = archive
    run = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert run.returncode == 0, run.stderr
    report = json.loads(out.read_text())
    arm = report["arms"]["dna"]
    assert arm["baseline"]["SNV"] == {"tp": 2, "fp": 4, "fn": 1}
    assert arm["ll_only"]["ALT2"] == {"tp": 2, "fp": 3, "fn": 0}
    assert arm["ll_il"]["SNV"] == {"tp": 1, "fp": 2, "fn": 2}
    assert arm["ll_il"]["ALT2"] == {"tp": 1, "fp": 2, "fn": 1}
    assert arm["ll_fd"]["SNV"] == {"tp": 2, "fp": 2, "fn": 1}
    assert arm["ll_il"]["removed_tp"] == [["chr1", 2, "A", "G"]]
    assert arm["ll_il"]["removed_fp"] == [["chr1", 3, "A", "G"], ["chr1", 4, "A", "G"]]
    assert arm["ll_il"]["unassessed_calls"] == 1
    assert not report["prespecified_success"]


@pytest.mark.parametrize(("corrupt", "diagnostic"), [
    ("bad_il_sha", "checksum"), ("duplicate_join", "duplicate canonical SNV"),
    ("outcome_mismatch", "exact SNV outcomes disagree"), ("denominator_mismatch", "truth denominators"),
])
def test_replay_fails_closed_on_inconsistent_frozen_evidence(archive, corrupt, diagnostic):
    argv, out = archive
    archive_json = Path(argv[argv.index("--archive") + 1])
    document = json.loads(archive_json.read_text())
    if corrupt in {"bad_il_sha", "duplicate_join"}:
        table = Path(argv[argv.index("--il-counts") + 1])
        with table.open("a") as output:
            output.write("chr1,7,A,G,20,2\n")
        if corrupt == "duplicate_join":
            receipt = Path(argv[argv.index("--il-receipt") + 1])
            body = json.loads(receipt.read_text())
            body["counts_sha256"] = binding(table)["sha256"]
            receipt.write_text(json.dumps(body))
    elif corrupt == "outcome_mismatch":
        features = Path(document["arms"]["dna"]["inputs"]["features"]["path"])
        features.write_text(features.read_text().replace("chr1,7,FP", "chr1,8,FP"))
        document["arms"]["dna"]["inputs"]["features"] = binding(features)
    else:
        document["truth_denominators"]["ALT2"] += 1
    archive_json.write_text(json.dumps(document))
    argv[argv.index("--archive-sha256") + 1] = binding(archive_json)["sha256"]

    run = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert run.returncode == 2
    assert diagnostic in run.stderr
    assert not out.exists()
