"""Public CLI tests for the WES ALT2 audit and receipt handoff."""

import csv
import gzip
import hashlib
import json
import subprocess
import sys

import pytest
from pathlib import Path

CLI = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/audit_wes_alt2_evidence.py"
SAMPLE = "PRJNA298330_3942"
HOLDOUT = "PRJNA298376_9999"
REF_SHA = "a" * 64
KEY = ("sample_id", "CHROM", "POS", "REF", "ALT")


def allele(pos):
    return [SAMPLE, "chr2", pos, "A", "C"]


def write_json(path, value):
    path.write_text(json.dumps(value), encoding="utf-8")
    return {"path": str(path), "sha256": digest(path)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(path, header, rows):
    with gzip.open(path, "wt", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)
    return {"path": str(path), "sha256": digest(path), "rows": len(rows)}


def rows(path):
    with gzip.open(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def invoke(tmp_path, inventory, policy, outdir, *extra):
    return subprocess.run(
        [sys.executable, str(CLI), "--inventory-dir", str(inventory), "--policy", str(policy),
         "--outdir", str(tmp_path / outdir), *map(str, extra)],
        capture_output=True, text=True, check=False,
    )


def fixture(tmp_path, *, leaks=False):
    inventory = tmp_path / "inventory"
    inventory.mkdir()
    columns = (*KEY, "project_id", "depth_band", "screen_eligibility", "admission",
               "candidate_membership", "alt_agreement", "precap_td_depth", "precap_td_alt", "precap_td_vaf")
    primaries = [
        [*allele(pos), "PRJNA298330", "20_39", "primary", "unassessed", membership, agreement, 25, 2, .08]
        for pos, membership, agreement in (
            (10, "exact_match", "both_alt2"), (20, "exact_match", "both_alt2"),
            (30, "exact_match", "both_alt2"), (40, "exact_match", "both_alt2"),
            (50, "known_miss", "unmeasured"), (60, "exact_match", "both_alt2"),
            (70, "exact_match", "both_alt2"), (80, "exact_match", "both_alt2"),
        )
    ]
    outputs = {
        "inventory.tsv.gz": write_tsv(inventory / "inventory.tsv.gz", columns, primaries),
        "normal_uninformative.tsv.gz": write_tsv(inventory / "normal_uninformative.tsv.gz", columns, []),
    }
    # Nomination sites are independently verified as exact ALT2 production candidates.
    candidates = write_tsv(tmp_path / "candidate_keys.tsv.gz", (
        *KEY, "variant_type", "td_alt",
    ), [[*allele(pos), "SNV", 2] for pos in (110, 120, 130)])
    reserved = write_json(tmp_path / "reserved.review.json", {
        "schema_version": 1, "samples": [{"sample_id": HOLDOUT, "sample_pool": "reserved"}],
    })
    receipt = write_json(inventory / "receipt.json", {
        "schema": "wes_alt2_inventory_receipt.v1",
        "reference": {"build": "GRCh38", "fasta_sha256": REF_SHA},
        "train_contigs": [f"chr{i}" for i in range(2, 21)],
        "inputs": {"samples": {SAMPLE: {"candidate_keys.tsv.gz": candidates}}, "sample_pools": {"reserved": reserved}},
        "outputs": outputs,
    })
    bindings = {
        "identities": write_json(tmp_path / "identities.json", {
            "schema": "wes_alt2_sample_identities.v1",
            "samples": [
                {"sample_id": SAMPLE, "project_id": "PRJNA298330", "sample_scope": "pilot",
                 "split": "train", "patient_id": "patient-a", "replicate_group": "replicate-a", "assay": "WES"},
                {"sample_id": HOLDOUT, "project_id": "PRJNA298376", "sample_scope": "held_out",
                 "split": "development", "patient_id": "patient-b",
                 "replicate_group": "replicate-a" if leaks else "replicate-b", "assay": "WES"},
            ],
        }),
        "anchors": write_json(tmp_path / "anchors.json", {
            "schema": "wes_alt2_exact_alleles.v1", "reference_fasta_sha256": REF_SHA, "keys": [allele(70)],
        }),
        "known_positives": write_json(tmp_path / "known.json", {
            "schema": "wes_alt2_exact_alleles.v1", "reference_fasta_sha256": REF_SHA, "keys": [allele(40)],
        }),
        "positive_nominations": write_json(tmp_path / "nominations.json", {
            "schema": "wes_alt2_positive_nominations.v1", "reference_fasta_sha256": REF_SHA,
            "rows": [
                {"key": allele(110), "precap_td_depth": 28, "precap_td_alt": 2},
                {"key": allele(120), "precap_td_depth": 18, "precap_td_alt": 2},
                {"key": allele(130), "precap_td_depth": 25, "precap_td_alt": 2},
            ],
        }),
    }

    def source(source_id, kind, observations):
        return {"kind": kind, **write_json(tmp_path / f"{source_id}.json", {
            "schema": "wes_alt2_evidence_source.v1", "source_id": source_id, "kind": kind,
            "reference_fasta_sha256": REF_SHA, "method": "fixture independent measurement",
            "rows": [{"key": allele(pos), "status": "assessed", **fields} for pos, fields in observations],
        })}

    independent = [(pos, {"tumor_depth": depth, "tumor_alt": alt}) for pos, depth, alt in (
        (20, 20, 0), (30, 40, 0), (40, 40, 0), (60, 40, 0), (70, 40, 0), (80, 40, 1),
    )]
    somatic = [(pos, {"tumor_depth": 160, "tumor_alt": 12, "normal_depth": 80, "normal_alt": 0,
                      "classification": "Somatic"}) for pos in (60, 110, 120)]
    sources = {
        "artifact": source("artifact", "alignment_artifact", [(10, {
            "rule_id": "reproduced_misalignment", "replicates": ["method-a", "method-b"],
            "observation": "Worked example of a reproduced mapping ambiguity.",
        })]),
        "independent": source("independent", "independent_tumor", independent),
        "somatic": source("somatic", "independent_somatic", somatic),
    }
    policy = tmp_path / "policy.json"
    write_json(policy, {
        "schema": "wes_alt2_evidence_policy.v1",
        "run_class": "fixture",
        "inventory_receipt_sha256": receipt["sha256"],
        "sampling": {
            "seed": "test-frozen-seed",
            "per_sample_depth": {"negative_selected": 8, "negative_near_miss": 4, "positive_selected": 3,
                                 "positive_near_miss": 2},
        },
        "review_procedure": "Review exact allele observations against the frozen source binding.",
        "rules": {"negative_confidence": .95, "min_positive_tumor_alt": 3,
                  "min_positive_normal_depth": 30, "min_positive_rows": 2,
                  "artifact_rules": ["reproduced_misalignment"]},
        "bindings": bindings, "sources": sources,
    })
    return inventory, policy


def adjudicate(tmp_path, inventory, policy):
    result = invoke(tmp_path, inventory, policy, "plan")
    assert result.returncode == 0, result.stderr
    plan = tmp_path / "plan" / "review_plan.json"
    review = tmp_path / "review.json"
    source_ids = {
        10: ["artifact"], 20: ["independent"], 30: ["independent"], 40: ["independent"],
        60: ["independent", "somatic"], 70: ["independent"], 80: ["independent"],
        110: ["somatic"], 120: ["somatic"],
    }
    write_json(review, {
        "schema": "wes_alt2_evidence_review.v1", "plan_sha256": digest(plan),
        "entries": [{"key": allele(pos), "reviewer": "fixture-reviewer", "source_ids": ids}
                    for pos, ids in source_ids.items()],
    })
    return invoke(tmp_path, inventory, policy, "adjudicated", "--plan", plan, "--review", review)


def test_admission_requires_affirmative_nonconflicting_allele_evidence(tmp_path):
    inventory, policy = fixture(tmp_path)
    result = adjudicate(tmp_path, inventory, policy)
    assert result.returncode == 0, result.stderr
    output = tmp_path / "adjudicated"
    assert {int(row["POS"]) for row in rows(output / "weak_negatives.tsv.gz")} == {10, 30}
    assert {int(row["POS"]) for row in rows(output / "independent_positives.tsv.gz")} == {110}
    audited = {int(row["POS"]): row for row in rows(output / "evidence_audit.tsv.gz")}
    assert {pos: audited[pos]["reason"] for pos in (20, 40, 50, 60, 70, 80, 120, 130)} == {
        20: "insufficient_tumor_detection_limit",
        40: "known_positive_collision",
        50: "candidate_known_miss",
        60: "conflicting_evidence",
        70: "anchor_collision",
        80: "independent_tumor_alt_observed",
        120: "no_admitted_negative_in_assay_depth_band",
        130: "awaiting_review",
    }
    assert audited[50]["population"] == "negative_near_miss"
    assert audited[50]["inclusion_probability"] == "1"
    assert audited[40]["review_outcome"] == "affirmative_negative_support"
    assert audited[50]["review_outcome"] == "awaiting_review"
    receipt = json.loads((output / "receipt.json").read_text())
    assert receipt["training_approved"] is False
    for name, declaration in receipt["outputs"].items():
        assert declaration["sha256"] == digest(output / name)
        if name.endswith(".gz"):
            assert declaration["rows"] == len(rows(output / name))


def test_observation_cannot_redeclare_its_bound_source_kind(tmp_path):
    inventory, policy_path = fixture(tmp_path)
    policy = json.loads(policy_path.read_text())
    path = Path(policy["sources"]["artifact"]["path"])
    source = json.loads(path.read_text())
    source["rows"][0]["kind"] = "independent_somatic"
    policy["sources"]["artifact"].update(write_json(path, source))
    write_json(policy_path, policy)
    result = invoke(tmp_path, inventory, policy_path, "audit")
    assert result.returncode == 1
    assert "source-level kind" in result.stderr
    assert not (tmp_path / "audit").exists()


def test_plan_retains_prohibited_replicate_rows_without_allowing_labels(tmp_path):
    inventory, policy = fixture(tmp_path, leaks=True)
    result = invoke(tmp_path, inventory, policy, "audit")
    assert result.returncode == 0, result.stderr
    output = tmp_path / "audit"
    audit = rows(output / "evidence_audit.tsv.gz")
    assert len(audit) == 11
    assert {row["reason"] for row in audit} == {"prohibited_split_or_replicate"}
    assert {row["label"] for row in audit} == {""}


@pytest.mark.parametrize("omitted", [True, False])
def test_admissions_are_held_if_reserved_identity_missing_or_declared_train(tmp_path, omitted):
    inventory, policy_path = fixture(tmp_path)
    policy = json.loads(policy_path.read_text())
    path = Path(policy["bindings"]["identities"]["path"])
    identities = json.loads(path.read_text())
    if omitted:
        identities["samples"].pop()
    else:
        identities["samples"][1].update(split="train", sample_scope="pilot")
    policy["bindings"]["identities"] = write_json(path, identities)
    write_json(policy_path, policy)

    result = adjudicate(tmp_path, inventory, policy_path)

    assert result.returncode == 0, result.stderr
    output = tmp_path / "adjudicated"
    receipt = json.loads((output / "receipt.json").read_text())
    assert receipt["reserved_identity_coverage"]["complete"] is False
    assert rows(output / "weak_negatives.tsv.gz") == []
    assert rows(output / "independent_positives.tsv.gz") == []
