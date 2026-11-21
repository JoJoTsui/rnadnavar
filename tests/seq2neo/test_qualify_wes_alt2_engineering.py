"""CLI acceptance at the frozen engineering-plan boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/qualify_wes_alt2_engineering.py"


@pytest.mark.parametrize(
    ("change", "expected"),
    [
        ({"schema": "wes-alt2-phase3-runtime-v1"}, "engineering plan"),
        ({"batches": [list(range(247))] * 5}, "unique"),
        ({"checkpoint_sha256": "wrong"}, "checkpoint_sha256"),
    ],
)
def test_rejects_bad_plan_without_publishing(tmp_path, change, expected):
    checkpoint = tmp_path / "checkpoint.pt"
    checkpoint.write_text("unused")
    tree = tmp_path / "tree"
    tree.mkdir()
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({
        "schema": "wes_alt2_engineering_plan.v1",
        "checkpoint_sha256": "a" * 64,
        "tree_catalog_sha256": "b" * 64,
        "tree": str(tree),
        "batches": [list(range(i * 247, (i + 1) * 247)) for i in range(5)],
        "seed": 42,
        "split_readiness": {"status": "verified"},
        **change,
    }))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--code-root", str(tmp_path),
         "--plan", str(plan), "--checkpoint", str(checkpoint),
         "--outdir", str(tmp_path / "receipt")],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 2
    assert expected in result.stderr
    assert not (tmp_path / "receipt").exists()



@pytest.mark.parametrize(
    ("defect", "expected"),
    [
        ("changed_shard", "checksum mismatch for shard-0.blob"),
        ("reserved_alias", "reserved patient"),
        ("different_vcf", "differs from the released training pool"),
    ],
)
def test_rejects_invalid_inputs_before_model_or_gpu_access(tmp_path, defect, expected):
    root = tmp_path / "code"
    root.mkdir()
    original = tmp_path / "source"
    original.mkdir()
    tree = tmp_path / "tree"
    tree.mkdir()
    checkpoint = original / "checkpoint.pt"
    checkpoint.write_bytes(b"test checkpoint")

    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    manifest = original / "source-manifest.json"
    label_vcf = original / "train.vcf"
    label_vcf.write_text("original label")
    other_vcf = original / "other.vcf"
    other_vcf.write_text("different label")
    manifest.write_text(json.dumps({
        "sample_id": "train", "status": "COMPLETE", "recipe": {"inputs": {"vcf": {
            "size": label_vcf.stat().st_size, "sha256": digest(label_vcf),
        }}},
    }))

    def binding(path):
        return {"path": str(path), "sha256": digest(path)}

    train_pool = original / "train.json"
    train_pool.write_text(json.dumps({"schema_version": 1, "samples": [
        {"sample_id": "train", "sample_pool": "train_pool", "vcf": str(label_vcf)},
    ]}))
    reserved_pool = original / "reserved.json"
    reserved_pool.write_text(json.dumps({"schema_version": 1, "samples": [
        {"sample_id": "held", "sample_pool": "reserved"},
    ]}))
    patients = original / "patients.tsv"
    train_patient = "donor-held" if defect == "reserved_alias" else "donor-train"
    patients.write_text(f"sample_id\tpatient_id\ntrain\t{train_patient}\nheld\tdonor-held\n")
    review = original / "review.tsv"
    review.write_text("sample_id\tCHROM\tPOS\tREF\tALT\ntrain\tchr2\t2\tA\tC\n")
    shards, bindings = [], {}
    for index in range(13):
        key = f"shard-{index}"
        shards.append({"key": key})
        files = {}
        for suffix in (".blob", ".idx.npz", ".meta.npz"):
            path = original / f"{key}{suffix}"
            path.write_bytes(b"staged payload")
            (tree / path.name).symlink_to(path)
            files[str(path)] = digest(path)
        bindings[key] = {"tree_files": files, "packed_sample_manifest": {
            "path": str(manifest), "sha256": digest(manifest),
        }}
    catalog = tree / "CATALOG.json"
    catalog.write_text(json.dumps({"schema": "evosomatic_example_shards_catalog_v1", "shards": shards}))
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({
        "schema": "wes_alt2_engineering_plan.v1", "reference": "GRCh38", "tree": str(tree),
        "checkpoint_sha256": digest(checkpoint), "tree_catalog_sha256": digest(catalog),
        "batches": [list(range(i * 247, (i + 1) * 247)) for i in range(5)],
        "seed": 42, "split_readiness": {
            "allowed_sample_ids": ["train"], "excluded_review_keys": 1,
            "train_pool": binding(train_pool), "reserved_pool": binding(reserved_pool),
            "patient_manifest": binding(patients), "review_observations": binding(review),
            "existing_label_vcfs": {"train": binding(other_vcf if defect == "different_vcf" else label_vcf)},
        },
        "shard_bindings": bindings,
    }))
    if defect == "changed_shard":
        (original / "shard-0.blob").write_text("changed")
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--code-root", str(root),
         "--plan", str(plan), "--checkpoint", str(checkpoint),
         "--outdir", str(tmp_path / "receipt")],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 2
    assert expected in result.stderr
    assert not (tmp_path / "receipt").exists()
