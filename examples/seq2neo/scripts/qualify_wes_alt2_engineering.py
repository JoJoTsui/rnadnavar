#!/usr/bin/env python3
"""Rehearse a published model checkpoint on one bounded engineering workload."""

import argparse
import csv
import hashlib
import json
import math
import os
import pickle
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

BATCH_SIZE = 247
TRAIN_STEPS = 4
RESTART_AFTER = 2
TRAIN_CONTIGS = {f"chr{index}" for index in range(2, 21)}
SOURCE_SENTINELS = (
    "scripts/example_tree_dataset.py", "train_pipeline_v3.py",
    "evosomatic/packed_dataset_v2.py", "evosomatic/phase2_v2.py",
)


def file_digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            digest.update(block)
    return digest.hexdigest()


def bind(path, expected=None):
    observed = file_digest(path)
    if expected is not None and expected != observed:
        raise ValueError(f"checksum mismatch for {path.name}")
    return {"path": str(path), "sha256": observed, "size": path.stat().st_size}


def read_plan(path):
    raw = path.read_bytes()
    document = json.loads(raw)
    if not isinstance(document, dict) or document.get("schema") != "wes_alt2_engineering_plan.v1":
        raise ValueError("expected a WES ALT2 engineering plan")
    for key in ("checkpoint_sha256", "tree_catalog_sha256"):
        if not isinstance(document.get(key), str) or not re.fullmatch(r"[0-9a-f]{64}", document[key]):
            raise ValueError(f"invalid {key}")
    batches = document.get("batches")
    if (not isinstance(batches, list) or len(batches) != TRAIN_STEPS + 1
            or any(not isinstance(batch, list) or len(batch) != BATCH_SIZE for batch in batches)):
        raise ValueError("expected four 247-record optimizer batches and one 247-record probe")
    indices = [index for batch in batches for index in batch]
    if any(type(index) is not int or index < 0 for index in indices) or len(set(indices)) != len(indices):
        raise ValueError("all planned indices must be unique nonnegative integers")
    if type(document.get("seed")) is not int or not 0 <= document["seed"] < 2**32:
        raise ValueError("invalid plan seed")
    if not isinstance(document.get("tree"), str) or not Path(document["tree"]).is_absolute():
        raise ValueError("plan tree must be an absolute path")
    readiness = document.get("split_readiness", {})
    allowed = readiness.get("allowed_sample_ids") if isinstance(readiness, dict) else None
    if (not isinstance(allowed, list) or not allowed or any(not isinstance(x, str) or not x for x in allowed)
            or len(set(allowed)) != len(allowed)):
        raise ValueError("plan must include a unique allowed_sample_ids list")
    return document, {"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "size": len(raw)}


def bind_planned_file(record):
    path = Path(record["path"])
    expected = record["sha256"]
    if not path.is_absolute() or not isinstance(expected, str) or not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("expected an absolute source path and SHA-256")
    return bind(path, expected)


def mutable_sources(root):
    for name in SOURCE_SENTINELS:
        if not (root / name).is_file():
            raise ValueError(f"missing optimization source {name}")
    paths = set(root.glob("*.py"))
    for folder in ("evosomatic", "scripts"):
        paths.update(path for path in (root / folder).rglob("*.py") if "__pycache__" not in path.parts)
    return {str(path.relative_to(root)): bind(path) for path in sorted(paths)}


def released_pool(path, role):
    document = json.loads(path.read_bytes())
    rows = document["samples"]
    samples = {row["sample_id"]: row for row in rows if row["sample_pool"] == role}
    if document.get("schema_version") != 1 or len(samples) != len(rows) or not samples:
        raise ValueError(f"invalid or duplicate entries in released {role} manifest")
    return samples


def bind_split(split):
    bindings = {
        field: bind_planned_file(split[field])
        for field in ("train_pool", "reserved_pool", "patient_manifest", "review_observations")
    }
    for field, record in bindings.items():
        expected = split.get(f"{field}_sha256")
        if expected is not None and expected != record["sha256"]:
            raise ValueError(f"inconsistent {field} digest in the plan")
    paths = {field: Path(record["path"]) for field, record in bindings.items()}
    train = released_pool(paths["train_pool"], "train_pool")
    reserved = released_pool(paths["reserved_pool"], "reserved")
    allowed = set(split["allowed_sample_ids"])
    if not allowed <= train.keys() or allowed & reserved.keys():
        raise ValueError("allowlist must use released training aliases outside the reserved pool")
    with paths["patient_manifest"].open(encoding="utf-8", newline="") as stream:
        patients = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            sample, patient = row["sample_id"], row["patient_id"]
            if not sample or not patient or (sample in patients and patients[sample] != patient):
                raise ValueError("patient identity manifest contains missing or conflicting IDs")
            patients[sample] = patient
    if not (allowed | reserved.keys()) <= patients.keys():
        raise ValueError("patient manifest does not resolve all allowed and reserved aliases")
    assigned_patients = {patients[sample] for sample in allowed}
    held_out = {patients[sample] for sample in reserved}
    if assigned_patients & held_out:
        raise ValueError("training allowlist includes a reserved patient through an alias")
    if len(assigned_patients) != len(allowed):
        raise ValueError("engineering allowlist repeats an underlying patient")

    originals = split["existing_label_vcfs"]
    if set(originals) != allowed:
        raise ValueError("the existing label VCF declarations must match the sample allowlist")
    labels = {}
    for sample, original in sorted(originals.items()):
        declared = bind_planned_file(original)
        source = (paths["train_pool"].parent / train[sample]["vcf"]).resolve(strict=True)
        if not Path(declared["path"]).samefile(source):
            raise ValueError(f"{sample} label VCF differs from the released training pool")
        labels[sample] = declared

    observed = set()
    held_alleles = set()
    with paths["review_observations"].open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            sample, chrom, ref, alt = (row[key] for key in ("sample_id", "CHROM", "REF", "ALT"))
            # Review packets use VCF positions while cached example positions start at zero.
            position = int(row["POS"]) - 1
            key = (sample, chrom, position, ref, alt)
            if sample not in patients or position < 0 or key in observed:
                raise ValueError("invalid or duplicate queued review allele")
            observed.add(key)
            held_alleles.add((patients[sample], chrom, position, ref, alt))
    if not observed or len(observed) != split["excluded_review_keys"]:
        raise ValueError("queued review allele count differs from the plan")
    return bindings, labels, patients, held_alleles


def bind_tree(tree, plan, labels):
    catalog_path = tree / "CATALOG.json"
    catalog = bind(catalog_path, plan["tree_catalog_sha256"])
    catalog_data = json.loads(catalog_path.read_bytes())
    keys = [row["key"] for row in catalog_data["shards"]]
    declared = plan["shard_bindings"]
    if (catalog_data.get("schema") != "evosomatic_example_shards_catalog_v1"
            or len(keys) != 13 or len(set(keys)) != 13 or set(keys) != set(declared)):
        raise ValueError("catalog must contain exactly the 13 declared workload shards")
    evidence = {}
    for key in keys:
        if not isinstance(key, str) or not re.fullmatch(r"[a-zA-Z0-9_-]+", key):
            raise ValueError("invalid workload shard key")
        declaration = declared[key]
        files = declaration["tree_files"]
        expected_paths = [
            (tree / f"{key}{suffix}").resolve(strict=True)
            for suffix in (".blob", ".idx.npz", ".meta.npz")
        ]
        if not isinstance(files, dict) or set(files) != set(map(str, expected_paths)):
            raise ValueError(f"staged tree links differ from the frozen binding for {key}")
        source_manifest = bind_planned_file(declaration["packed_sample_manifest"])
        source = json.loads(Path(source_manifest["path"]).read_bytes())
        sample = source["sample_id"]
        label = source["recipe"]["inputs"]["vcf"]
        if (source.get("status") != "COMPLETE" or sample not in labels
                or any(label[field] != labels[sample][field] for field in ("sha256", "size"))):
            raise ValueError(f"packed label publication differs from the released label VCF for {key}")
        evidence[key] = {
            "sample_id": sample, "tree_files": [bind_planned_file({"path": str(path), "sha256": files[str(path)]})
                           for path in expected_paths],
            "packed_sample_manifest": source_manifest,
        }
    return {"catalog": catalog, "shards": evidence}


def tensor_digest(value, torch):
    digest = hashlib.sha256()

    def emit(data):
        digest.update(len(data).to_bytes(8, byteorder="big"))
        digest.update(data)

    def visit(item):
        if isinstance(item, torch.Tensor):
            emit(b"tensor")
            emit(str(item.dtype).encode())
            emit(json.dumps(list(item.shape)).encode())
            values = item.detach().cpu().contiguous().reshape(-1).view(torch.uint8)
            emit(values.numpy().tobytes())
        elif isinstance(item, dict):
            emit(b"dict")
            emit(str(len(item)).encode())
            for key in sorted(item):
                visit(key)
                visit(item[key])
        elif isinstance(item, (list, tuple)):
            emit(type(item).__name__.encode())
            emit(str(len(item)).encode())
            for entry in item:
                visit(entry)
        else:
            emit(b"scalar")
            emit(json.dumps(item, allow_nan=False).encode())

    visit(value)
    return digest.hexdigest()


def checkpoint_fields(document):
    if not isinstance(document, dict):
        raise TypeError("published checkpoint is not a mapping")
    config = document.get("frozen_config")
    if isinstance(config, dict) and "model_config" in config:
        config = config["model_config"]
    model = document.get("model", document.get("model_state_dict", document.get("state_dict")))
    if not isinstance(config, dict) or not isinstance(model, dict):
        raise TypeError("published checkpoint must contain a model state and frozen model configuration")
    return config, model


def collect_batches(plan, tree, dataset_class, collate, torch, patients, held_alleles, shard_owners):
    loaded = time.perf_counter()
    reader = dataset_class(tree)
    try:
        if max(index for indices in plan["batches"] for index in indices) >= len(reader):
            raise ValueError("plan contains a site outside the staged example tree")
        seen_keys = set()
        batches, receipts = [], []
        allowed = set(plan["split_readiness"]["allowed_sample_ids"])
        for indices in plan["batches"]:
            started = time.perf_counter()
            items = [reader[index] for index in indices]
            audit = [row["audit"] for row in items]
            keys = [(row["sample_id"], row["chrom"], row["pos"], row["ref"], row["alt"]) for row in audit]
            if any(sample not in allowed or chrom not in TRAIN_CONTIGS for sample, chrom, *_ in keys):
                raise ValueError("site is outside the engineering plan's allowed samples or train contigs")
            if len(set(keys)) != len(keys) or seen_keys.intersection(keys):
                raise ValueError("found repeated sample allele in frozen workload")
            seen_keys.update(keys)
            if any((patients[sample], *allele) in held_alleles for sample, *allele in keys):
                raise ValueError("engineering workload contains an allele held for review in that patient")
            shard_ids = [int(reader._index[index, 0]) for index in indices]
            if any(key[0] != shard_owners[reader.keys[shard_id]]
                   for shard_id, key in zip(shard_ids, keys, strict=True)):
                raise ValueError("cached site sample differs from its released shard publication")
            shards = Counter(shard_ids)
            if len(shards) != 13 or any(count != 19 for count in shards.values()):
                raise ValueError("expected 19 records from each of 13 shards per batch")
            batch = collate(items)
            batches.append(batch)
            receipts.append({
                "site_order_sha256": tensor_digest(keys, torch),
                "collated_sha256": tensor_digest(batch, torch),
                "class_counts": torch.bincount(batch["label"], minlength=3).tolist(),
                "records": len(keys), "shards": len(shards),
                "load_collate_hash_seconds": time.perf_counter() - started,
            })
    finally:
        reader.close()
    return batches, receipts, time.perf_counter() - loaded


def execute(plan, tree, checkpoint, root, scratch, patients, held_alleles, shard_owners):
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(root), str(root / "scripts")]
    import numpy as np
    import torch
    from evosomatic.packed_dataset_v2 import collate_packed_v2, move_to_device
    from evosomatic.phase2_v2 import phase2_loss
    from example_tree_dataset import ExampleTreeDataset
    from numpy.core.multiarray import _reconstruct
    from train_pipeline_v3 import make_model

    for module, path in (
        ("train_pipeline_v3", "train_pipeline_v3.py"),
        ("example_tree_dataset", "scripts/example_tree_dataset.py"),
        ("evosomatic.packed_dataset_v2", "evosomatic/packed_dataset_v2.py"),
        ("evosomatic.phase2_v2", "evosomatic/phase2_v2.py"),
    ):
        actual = Path(sys.modules[module].__file__).resolve()
        if actual != (root / path).resolve():
            raise ValueError(f"loaded {module} outside the requested optimization checkout")
    torch.set_num_threads(2)
    if not torch.cuda.is_available() or not torch.cuda.is_bf16_supported():
        raise ValueError("engineering run requires a BF16-capable CUDA GPU")
    torch.manual_seed(plan["seed"])
    device = torch.device("cuda")
    checkpoint_start = time.perf_counter()
    # The authenticated archive includes a NumPy MT19937 state alongside its tensors.
    # Keep the exception scoped to this safe loader invocation.
    with torch.serialization.safe_globals([_reconstruct, np.ndarray, np.dtype, type(np.dtype("uint32"))]):
        artifact = torch.load(checkpoint, map_location="cpu", weights_only=True, mmap=True)
    config, model_weights = checkpoint_fields(artifact)
    model = make_model(config).to(device)
    model.load_state_dict(model_weights, strict=True)
    checkpoint_seconds = time.perf_counter() - checkpoint_start
    del artifact, model_weights
    initial_parameters = tensor_digest(dict(model.named_parameters()), torch)
    batches, batch_receipts, read_seconds = collect_batches(
        plan, tree, ExampleTreeDataset, collate_packed_v2, torch, patients, held_alleles, shard_owners,
    )
    optimizer_options = {"lr": float(config.get("lr", 1e-4)), "weight_decay": float(config.get("weight_decay", 0.01))}
    if not all(math.isfinite(setting) for setting in optimizer_options.values()) or optimizer_options["lr"] <= 0:
        raise ValueError("engineering optimizer configuration is invalid")
    optimizer = torch.optim.AdamW(model.parameters(), **optimizer_options)
    boundary = scratch / "restart.pt"

    def step(network, adam, index):
        batch = move_to_device(batches[index], device)
        torch.cuda.synchronize()
        started = time.perf_counter()
        adam.zero_grad(set_to_none=True)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            model_output = network(batch)
            loss, _ = phase2_loss(
                model_output, batch["label"],
                aux_weight=float(config.get("aux_weight", 0.0)),
                consistency_weight=float(config.get("consistency_weight", 0.0)),
                consistency_warmup_steps=int(config.get("consistency_warmup_steps", 0)),
                global_step=index, collect_diagnostics=False,
            )
        if not torch.isfinite(loss).item() or not torch.isfinite(model_output["main_logits"]).all().item():
            raise ValueError(f"nonfinite training loss or logits at step {index + 1}")
        loss.backward()
        adam.step()
        torch.cuda.synchronize()
        return {"seconds": time.perf_counter() - started, "loss": float(loss.detach())}

    def probe(network):
        network.eval()
        batch = move_to_device(batches[-1], device)
        started = time.perf_counter()
        with torch.no_grad(), torch.autocast("cuda", dtype=torch.bfloat16):
            logits = network(batch)["main_logits"]
        if not torch.isfinite(logits).all().item():
            raise ValueError("nonfinite held-aside decision probe")
        return {"logits_sha256": tensor_digest(logits, torch),
                "decisions_sha256": tensor_digest(logits.argmax(dim=-1), torch),
                "seconds": time.perf_counter() - started}

    model.train()
    steps = []
    for index in range(TRAIN_STEPS):
        steps.append(step(model, optimizer, index))
        if index + 1 == RESTART_AFTER:
            save_started = time.perf_counter()
            torch.save({"model": model.state_dict(), "optimizer": optimizer.state_dict(),
                        "cpu_rng": torch.get_rng_state(), "cuda_rng": torch.cuda.get_rng_state(),
                        "next_step": RESTART_AFTER}, boundary)
            save_seconds = time.perf_counter() - save_started
    final_model = tensor_digest(model.state_dict(), torch)
    final_optimizer = tensor_digest(optimizer.state_dict(), torch)
    updated = tensor_digest(dict(model.named_parameters()), torch) != initial_parameters
    final_probe = probe(model)
    del model, optimizer

    restore_started = time.perf_counter()
    restored = make_model(config).to(device)
    resumed_optimizer = torch.optim.AdamW(restored.parameters(), **optimizer_options)
    state = torch.load(boundary, weights_only=True, map_location="cpu")
    restored.load_state_dict(state["model"], strict=True)
    resumed_optimizer.load_state_dict(state["optimizer"])
    torch.set_rng_state(state["cpu_rng"])
    torch.cuda.set_rng_state(state["cuda_rng"])
    restore_seconds = time.perf_counter() - restore_started
    restored.train()
    resumed = [step(restored, resumed_optimizer, index) for index in range(state["next_step"], TRAIN_STEPS)]
    resumed_probe = probe(restored)
    gates = {
        "strict_checkpoint_load": True,
        "parameters_changed": updated,
        "finite_losses_and_logits": True,
        "exact_frozen_batch_tensors": all(
            tensor_digest(batch, torch) == identity["collated_sha256"]
            for batch, identity in zip(batches, batch_receipts, strict=True)
        ),
        "exact_restart_losses": [s["loss"] for s in steps[RESTART_AFTER:]] == [s["loss"] for s in resumed],
        "exact_final_model": final_model == tensor_digest(restored.state_dict(), torch),
        "exact_final_optimizer": final_optimizer == tensor_digest(resumed_optimizer.state_dict(), torch),
        "exact_probe_logits": final_probe["logits_sha256"] == resumed_probe["logits_sha256"],
        "exact_probe_decisions": final_probe["decisions_sha256"] == resumed_probe["decisions_sha256"],
    }
    return {
        "gates": gates, "steps": steps, "resumed_steps": resumed,
        "held_aside_probe": final_probe, "resumed_probe": resumed_probe,
        "batches": batch_receipts, "optimizer": {"name": "AdamW", "initial_state": "fresh", **optimizer_options},
        "training_start": "published model weights", "precision": "bf16",
        "final_model_sha256": final_model, "final_optimizer_sha256": final_optimizer,
        "restart_checkpoint_sha256": file_digest(boundary),
        "restart_scope": "checkpoint disk reload into a fresh model and optimizer in the same process",
        "timing_seconds": {"input_checkpoint_load": checkpoint_seconds, "load_collate_hash": read_seconds,
                           "checkpoint_write": save_seconds, "checkpoint_restore": restore_seconds},
        "environment": {"python": sys.version.split()[0], "torch": str(torch.__version__),
                        "cuda": torch.version.cuda, "gpu": torch.cuda.get_device_name(device)},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("code-root", "plan", "checkpoint", "outdir"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    args = parser.parse_args()
    try:
        started = time.perf_counter()
        plan, plan_binding = read_plan(args.plan.resolve())
        tree = Path(plan["tree"]).resolve()
        checkpoint = args.checkpoint.resolve()
        root = args.code_root.resolve()
        out = args.outdir.resolve()
        if (args.outdir.is_symlink() or out.exists() or out.is_relative_to(tree)
                or out.is_relative_to(root) or out.is_relative_to(checkpoint.parent)
                or args.plan.resolve().is_relative_to(out)):
            raise ValueError("qualification output must be a fresh directory outside read-only inputs")
        if plan.get("reference") != "GRCh38":
            raise ValueError("engineering workload reference must be GRCh38")
        checkpoint_binding = bind(checkpoint, plan["checkpoint_sha256"])
        split_bindings, labels, patients, held_alleles = bind_split(plan["split_readiness"])
        tree_binding = bind_tree(tree, plan, labels)
        shard_owners = {key: record["sample_id"] for key, record in tree_binding["shards"].items()}
        harness = bind(Path(__file__).resolve())
        sources = mutable_sources(root)
        head = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
        with tempfile.TemporaryDirectory(prefix=".engineering-", dir=out.parent) as directory:
            stage = Path(directory)
            receipt = execute(plan, tree, checkpoint, root, stage, patients, held_alleles, shard_owners)
            if bind_tree(tree, plan, labels) != tree_binding:
                raise ValueError("staged tree changed during qualification")
            if mutable_sources(root) != sources:
                raise ValueError("optimization source closure changed during qualification")
            for bound in (plan_binding, checkpoint_binding, harness, *split_bindings.values(), *labels.values()):
                bind(Path(bound["path"]), bound["sha256"])
            qualified = all(receipt["gates"].values())
            receipt.update(
                schema="wes_alt2_engineering_qualification.v1",
                scope="bounded existing-label engineering workload",
                status="qualified" if qualified else "failed",
                primary_pilot_training_approved=False,
                eligible_for_g3=False,
                code={"root": str(root), "head": head, "inputs": sources, "harness_sha256": harness["sha256"]},
                inputs={"plan": plan_binding, "tree": tree_binding, "checkpoint": checkpoint_binding,
                        "split_evidence": split_bindings, "existing_label_vcfs": labels},
                artifacts={"restart_checkpoint": {
                    "path": "restart.pt", "sha256": receipt["restart_checkpoint_sha256"],
                    "size": (stage / "restart.pt").stat().st_size,
                }},
            )
            receipt["timing_seconds"]["harness_wall"] = time.perf_counter() - started
            staged_receipt = stage / "receipt.json"
            staged_receipt.write_text(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False) + "\n")
            out.mkdir(mode=0o700)
            os.link(stage / "restart.pt", out / "restart.pt")
            os.link(staged_receipt, out / "receipt.json")
            print(json.dumps({"status": receipt["status"], "receipt": str(out / "receipt.json")}))
            return 0 if qualified else 2
    except (OSError, RuntimeError, ValueError, KeyError, TypeError, pickle.UnpicklingError,
            subprocess.CalledProcessError) as exc:
        parser.exit(2, f"engineering qualification failed: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
