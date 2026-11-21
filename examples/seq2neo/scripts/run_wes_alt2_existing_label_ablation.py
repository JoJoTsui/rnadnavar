#!/usr/bin/env python3
"""Run the bounded matched-step existing workflow-label ALT2 development ablation."""

import argparse
import csv
import ctypes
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

import qualify_wes_alt2_engineering as engineering

EPOCHS = 3
MODES = ("observed_rna", "rna_masked")


def read_probe_plan(path):
    raw = path.read_bytes()
    plan = json.loads(raw)
    if not isinstance(plan, dict) or plan.get("schema") != "wes_alt2_existing_label_probe.v1":
        raise ValueError("expected an existing-label ALT2 probe plan")
    if plan.get("reference") != "GRCh38":
        raise ValueError("the probe reference must be GRCh38")
    if not isinstance(plan.get("tree"), str) or not Path(plan["tree"]).is_absolute():
        raise ValueError("probe tree must be an absolute path")
    if not re.fullmatch(r"[0-9a-f]{64}", str(plan.get("tree_catalog_sha256"))):
        raise ValueError("invalid probe catalog checksum")
    batches = plan.get("batches")
    if (not isinstance(batches, list) or not batches
            or any(not isinstance(batch, list) or not 1 <= len(batch) <= 128 for batch in batches)):
        raise ValueError("each frozen probe batch must contain 1 to 128 rows")
    indices = [index for batch in batches for index in batch]
    if len(indices) > 4096:
        raise ValueError("the frozen probe may contain at most 4096 rows")
    if any(type(index) is not int or index < 0 for index in indices) or len(set(indices)) != len(indices):
        raise ValueError("frozen probe indices must be unique nonnegative integers")
    allowed = plan["split_readiness"]["allowed_sample_ids"]
    if (not isinstance(allowed, list) or not allowed or any(not isinstance(x, str) or not x for x in allowed)
            or len(set(allowed)) != len(allowed)):
        raise ValueError("the probe must declare a unique sample allowlist")
    return plan, {"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "size": len(raw)}


def reference_alt2_mask(batch):
    # Precap stores tumor DNA in modality 0 and tumor ALT count in field 2.
    return (batch["label"] == 0) & (batch["precap"][:, 0, 2] == 2)


def reference_alt2_ce(logits, batch):
    from torch.nn import functional

    return (functional.cross_entropy(logits, batch["label"], reduction="none") * reference_alt2_mask(batch)).mean()


def paired_metrics(rows, control, treatment):
    result = {}
    for stratum in ("all", "alt2"):
        counts = {arm: dict.fromkeys(("tp", "fp", "fn", "tn"), 0) for arm in ("control", "treatment")}
        paired = {key: [] for key in ("tp_gained", "tp_lost", "fp_gained", "fp_lost")}
        deltas = []
        for (key, is_alt2, label), (before, before_score), (after, after_score) in zip(
            rows, control, treatment, strict=True,
        ):
            if stratum == "alt2" and not is_alt2:
                continue
            observed = label == 2
            control_called, treatment_called = before == 2, after == 2
            categories = ("fn", "tp") if observed else ("tn", "fp")
            counts["control"][categories[control_called]] += 1
            counts["treatment"][categories[treatment_called]] += 1
            if control_called != treatment_called:
                prefix = "tp" if observed else "fp"
                direction = "gained" if treatment_called else "lost"
                paired[f"{prefix}_{direction}"].append(key)
            deltas.append(after_score - before_score)
        baseline = counts["control"]
        denominators = {
            "workflow_somatic": baseline["tp"] + baseline["fn"],
            "workflow_non_somatic": baseline["fp"] + baseline["tn"],
        }
        missing = [name for name, count in denominators.items() if not count]
        result[stratum] = {
            **counts, "denominators": denominators, "paired": paired,
            "paired_counts": {key: len(value) for key, value in paired.items()},
            "status": "insufficient" if missing else "measured",
            "missing_denominators": missing,
            "somatic_score_delta": {
                "changed": sum(delta != 0 for delta in deltas),
                "mean": math.fsum(deltas) / len(deltas) if deltas else None,
                "min": min(deltas, default=None), "max": max(deltas, default=None),
            },
        }
    return result


def collect_probe(plan, tree, dataset_class, collate, torch, patients, held_alleles, shard_owners):
    reader = dataset_class(tree)
    try:
        batches, receipts, rows = [], [], []
        seen = set()
        allowed = set(plan["split_readiness"]["allowed_sample_ids"])
        if max(index for batch in plan["batches"] for index in batch) >= len(reader):
            raise ValueError("plan contains a probe site outside the staged tree")
        for indices in plan["batches"]:
            items = [reader[index] for index in indices]
            keys = []
            for index, item in zip(indices, items, strict=True):
                audit = item["audit"]
                sample, chrom, pos, ref, alt = (audit[k] for k in ("sample_id", "chrom", "pos", "ref", "alt"))
                shard_key = reader.keys[int(reader._index[index, 0])]
                key = (sample, chrom, pos, ref, alt)
                if (chrom != "chr1" or sample not in allowed or sample != shard_owners[shard_key]
                        or (patients[sample], chrom, pos, ref, alt) in held_alleles):
                    raise ValueError("probe contains an ineligible or misbound site")
                if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt or key in seen:
                    raise ValueError("probe keys must be unique exact SNVs")
                seen.add(key)
                keys.append(key)
            batch = collate(items)
            if not torch.isin(batch["label"], torch.tensor([0, 1, 2])).all().item():
                raise ValueError("probe requires the three existing workflow labels")
            keyed_rows = zip(
                (engineering.tensor_digest(key, torch) for key in keys),
                (batch["precap"][:, 0, 2] == 2).tolist(), batch["label"].tolist(), strict=True,
            )
            rows.extend(keyed_rows)
            batches.append(batch)
            receipts.append({
                "site_order_sha256": engineering.tensor_digest(keys, torch),
                "collated_sha256": engineering.tensor_digest(batch, torch),
                "class_counts": torch.bincount(batch["label"], minlength=3).tolist(), "records": len(keys),
            })
        if {key[0] for key in seen} != allowed:
            raise ValueError("probe selection omits a declared patient sample")
        return batches, receipts, rows
    finally:
        reader.close()


def verify_batch_hashes(batches, receipts, torch):
    for batch, receipt in zip(batches, receipts, strict=True):
        if engineering.tensor_digest(batch, torch) != receipt["collated_sha256"]:
            raise ValueError("a frozen input batch changed during the ablation")


def execute(train, probe, checkpoint, root, train_evidence, probe_evidence):
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(root), str(root / "scripts")]
    import numpy as np
    import torch
    from evosomatic.packed_dataset_v2 import collate_packed_v2, move_to_device
    from evosomatic.packed_rna_dropout_v2 import apply_packed_rna_dropout
    from evosomatic.phase2_v2 import phase2_loss
    from example_tree_dataset import ExampleTreeDataset
    from numpy.core.multiarray import _reconstruct
    from train_pipeline_v3 import make_model

    for path in (*engineering.SOURCE_SENTINELS, "evosomatic/packed_rna_dropout_v2.py"):
        module = path.removeprefix("scripts/").removesuffix(".py").replace("/", ".")
        if Path(sys.modules[module].__file__).resolve() != (root / path).resolve():
            raise ValueError(f"loaded {module} outside the requested optimization checkout")
    torch.set_num_threads(2)
    if not torch.cuda.is_available() or not torch.cuda.is_bf16_supported():
        raise ValueError("ablation requires a BF16-capable CUDA GPU")
    device = torch.device("cuda")
    seed = train["seed"]
    train_batches, train_receipts, read_seconds = engineering.collect_batches(
        {**train, "batches": train["batches"][:engineering.TRAIN_STEPS]}, Path(train["tree"]),
        ExampleTreeDataset, collate_packed_v2, torch, *train_evidence,
    )
    exposures = [int(reference_alt2_mask(batch).sum()) for batch in train_batches]
    if not sum(exposures):
        raise ValueError("frozen training plan contains no Reference ALT2 exposure")
    probe_batches, probe_receipts, probe_rows = collect_probe(
        probe, Path(probe["tree"]), ExampleTreeDataset, collate_packed_v2, torch, *probe_evidence,
    )
    with torch.serialization.safe_globals([_reconstruct, np.ndarray, np.dtype, type(np.dtype("uint32"))]):
        artifact = torch.load(checkpoint, map_location="cpu", weights_only=True, mmap=True)
    config, weights = engineering.checkpoint_fields(artifact)
    del artifact
    optimizer_options = {"lr": float(config.get("lr", 1e-4)), "weight_decay": float(config.get("weight_decay", .01))}
    if not all(math.isfinite(value) for value in optimizer_options.values()) or optimizer_options["lr"] <= 0:
        raise ValueError("published optimizer settings are invalid")
    loss_options = {
        "aux_weight": float(config.get("aux_weight", 0.0)),
        "consistency_weight": float(config.get("consistency_weight", 0.0)),
        "consistency_warmup_steps": int(config.get("consistency_warmup_steps", 0)),
    }

    def evaluate(model):
        started = time.perf_counter()
        model.eval()
        predictions = {mode: [] for mode in MODES}
        counts = Counter()
        fingerprints = {mode: [] for mode in MODES}
        with torch.no_grad(), torch.autocast("cuda", dtype=torch.bfloat16):
            for source in probe_batches:
                batch = move_to_device(source, device)
                masked, _ = apply_packed_rna_dropout(batch, probability=1.0, seed=seed, cycle=0)
                present = batch["presence"][:, 2].bool()
                if masked["presence"][:, 2].any().item() or not torch.equal(masked["rna_dropout_mask"], present):
                    raise ValueError("RNA-masked probe did not mask every originally RNA-present site")
                counts["originally_rna_present"] += int(present.sum())
                counts["masked"] += int(masked["rna_dropout_mask"].sum())
                for mode, model_batch in zip(MODES, (batch, masked), strict=True):
                    logits = model(model_batch)["main_logits"]
                    if not torch.isfinite(logits).all().item():
                        raise ValueError("nonfinite held-aside probe logits")
                    decisions = logits.argmax(dim=-1).tolist()
                    scores = logits.float().softmax(dim=-1)[:, 2].tolist()
                    fingerprints[mode].append(engineering.tensor_digest(logits, torch))
                    predictions[mode].extend(zip(decisions, scores, strict=True))
        return predictions, {
            "logits_sha256_by_batch": fingerprints, "rna_rows": dict(counts),
            "seconds": time.perf_counter() - started,
        }

    runs, scores = {}, {}
    start = None
    for arm in ("control", "treatment"):
        torch.manual_seed(seed)
        model = make_model(config).to(device)
        model.load_state_dict(weights, strict=True)
        initial = engineering.tensor_digest(model.state_dict(), torch)
        if start is None:
            start = initial
            scores["checkpoint"], initial_probe = evaluate(model)
        elif initial != start:
            raise ValueError("arm did not start at identical checkpoint weights")
        optimizer = torch.optim.AdamW(model.parameters(), **optimizer_options)
        torch.manual_seed(seed)
        model.train()
        epochs = []
        for epoch in range(EPOCHS):
            steps = []
            for index, source in enumerate(train_batches):
                step = epoch * len(train_batches) + index
                batch = move_to_device(source, device)
                optimizer.zero_grad(set_to_none=True)
                with torch.autocast("cuda", dtype=torch.bfloat16):
                    output = model(batch)
                    logits = output["main_logits"]
                    base, _ = phase2_loss(
                        output, batch["label"], global_step=step, collect_diagnostics=False, **loss_options,
                    )
                    penalty = reference_alt2_ce(logits, batch) if arm == "treatment" else base.new_zeros(())
                    loss = base + penalty if arm == "treatment" else base
                if not torch.isfinite(loss).item() or not torch.isfinite(logits).all().item():
                    raise ValueError(f"nonfinite training loss or logits in {arm} at step {step + 1}")
                loss.backward()
                optimizer.step()
                steps.append({
                    "step": step + 1, "batch": index + 1, "reference_alt2_rows": exposures[index],
                    "ordinary_loss": float(base.detach()), "additional_ce": float(penalty.detach()),
                    "loss": float(loss.detach()),
                })
            epochs.append({
                "epoch": epoch + 1, "steps": steps,
                "mean_loss": math.fsum(s["loss"] for s in steps) / len(steps),
            })
        final = engineering.tensor_digest(model.state_dict(), torch)
        if final == start:
            raise ValueError(f"{arm} model weights did not change")
        scores[arm], measured = evaluate(model)
        runs[arm] = {
            "initial_model_sha256": initial, "final_model_sha256": final,
            "optimizer_steps": sum(len(epoch["steps"]) for epoch in epochs), "epochs": epochs, "probe": measured,
        }
        del model, optimizer

    verify_batch_hashes(train_batches, train_receipts, torch)
    verify_batch_hashes(probe_batches, probe_receipts, torch)
    metrics = {mode: paired_metrics(probe_rows, scores["control"][mode], scores["treatment"][mode]) for mode in MODES}
    for result in metrics.values():
        if any(result[key]["status"] == "insufficient" for key in ("all", "alt2")):
            result["signal"] = "insufficient"
        else:
            all_rows, alt2 = result["all"], result["alt2"]
            rec_held = all(x["treatment"]["tp"] >= x["control"]["tp"] for x in (all_rows, alt2))
            result["signal"] = "observed" if rec_held and alt2["treatment"]["fp"] < alt2["control"]["fp"] else "absent"

    return {
        "arms": runs, "starting_checkpoint_probe": initial_probe, "metrics": metrics,
        "train_batches": train_receipts, "probe_batches": probe_receipts, "training_read_seconds": read_seconds,
        "seed": seed, "optimizer": {"name": "AdamW", "initial_state": "fresh", **optimizer_options},
        "ordinary_loss": {"name": "phase2_loss", **loss_options},
        "reference_alt2_exposure": {"unique_rows": sum(exposures), "visits_per_arm": EPOCHS * sum(exposures)},
        "environment": {"python": sys.version.split()[0], "torch": str(torch.__version__),
                        "cuda": torch.version.cuda, "gpu": torch.cuda.get_device_name(device), "precision": "bf16"},
    }, probe_rows, scores


def write_predictions(path, rows, scores):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("site_sha256", "stored_alt2", "workflow_class", "mode", "arm", "argmax", "somatic_score"))
        for mode in MODES:
            for arm, predictions in scores.items():
                for (key, alt2, label), (decision, score) in zip(rows, predictions[mode], strict=True):
                    writer.writerow((key, int(alt2), label, mode, arm, decision, format(score, ".9g")))


def validate_shard_ownership(owners, probe_labels, patients):
    train_owners, probe_owners = owners
    if Counter(probe_owners.values()) != Counter(probe_labels.keys()):
        raise ValueError("probe must include one shard per declared sample")
    if {patients[sample] for sample in train_owners.values()} & {patients[sample] for sample in probe_owners.values()}:
        raise ValueError("underlying patients overlap between training and the chr1 probe")


def publish_packet(stage, out):
    # Linux renameat2 publishes both files together and protects even an empty destination.
    renameat2 = ctypes.CDLL(None, use_errno=True).renameat2
    renameat2.argtypes = (ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint)
    renameat2.restype = ctypes.c_int
    at_fdcwd, rename_noreplace = -100, 1
    if renameat2(at_fdcwd, os.fsencode(stage), at_fdcwd, os.fsencode(out), rename_noreplace) != 0:
        error = ctypes.get_errno()
        raise OSError(error, os.strerror(error), out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("code-root", "train-plan", "probe-plan", "checkpoint", "outdir"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    args = parser.parse_args()
    try:
        started = time.perf_counter()
        train, train_binding = engineering.read_plan(args.train_plan.resolve())
        probe, probe_binding = read_probe_plan(args.probe_plan.resolve())
        if train.get("reference") != "GRCh38":
            raise ValueError("the training reference must be GRCh38")
        root, checkpoint, out = args.code_root.resolve(), args.checkpoint.resolve(), args.outdir.resolve()
        trees = [Path(plan["tree"]).resolve() for plan in (train, probe)]
        if (args.outdir.is_symlink() or out.exists() or any(out.is_relative_to(path) for path in (root, *trees))
                or any(path.resolve().is_relative_to(out) for path in (args.train_plan, args.probe_plan, checkpoint))):
            raise ValueError("ablation output must be fresh and outside read-only inputs")
        checkpoint_binding = engineering.bind(checkpoint, train["checkpoint_sha256"])
        split_train, labels_train, patients_train, held_train = engineering.bind_split(train["split_readiness"])
        split_probe, labels_probe, patients_probe, held_probe = engineering.bind_split(probe["split_readiness"])
        if split_train != split_probe:
            raise ValueError("training and probe must share the same patient and release evidence")
        bindings = [engineering.bind_tree(tree, plan, labels) for tree, plan, labels in
                    zip(trees, (train, probe), (labels_train, labels_probe), strict=True)]
        owners = [{key: record["sample_id"] for key, record in binding["shards"].items()} for binding in bindings]
        # The engineering tree partitions each adaptation patient across multiple shards.
        validate_shard_ownership(owners, labels_probe, patients_train)
        harness = [engineering.bind(Path(module.__file__).resolve()) for module in (sys.modules[__name__], engineering)]
        sources = engineering.mutable_sources(root)
        head = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
        receipt, rows, scores = execute(
            train, probe, checkpoint, root, (patients_train, held_train, owners[0]), (patients_probe, held_probe, owners[1]),
        )
        for tree, plan, labels, expected in zip(trees, (train, probe), (labels_train, labels_probe), bindings, strict=True):
            if engineering.bind_tree(tree, plan, labels) != expected:
                raise ValueError("staged inputs changed during the ablation")
        if engineering.mutable_sources(root) != sources:
            raise ValueError("optimization source closure changed during the ablation")
        for record in (
            train_binding, probe_binding, checkpoint_binding, *harness, *split_train.values(),
            *labels_train.values(), *labels_probe.values(),
        ):
            engineering.bind(Path(record["path"]), record["sha256"])
        receipt.update(
            schema="wes_alt2_existing_label_ablation.v1", status="completed", reference="GRCh38",
            scope="bounded existing workflow-label ablation on historically used patients",
            primary_pilot_training_approved=False, eligible_for_g3=False,
            decision="raw three-class argmax", score_diagnostic="float32 Somatic softmax, no fitted threshold",
            label_definition="checkpoint class 2 versus the existing workflow's Reference and Germline classes",
            selection_scope="frozen chr1 panel enriched using existing labels and stored ALT2; counts are panel-conditional",
            rna_mask_scope="masking the RNA modality of these cached sites",
            code={"root": str(root), "head": head, "inputs": sources, "harness": harness},
            inputs={"train_plan": train_binding, "probe_plan": probe_binding, "checkpoint": checkpoint_binding,
                    "train_tree": bindings[0], "probe_tree": bindings[1], "split_evidence": split_train,
                    "train_label_vcfs": labels_train, "probe_label_vcfs": labels_probe},
        )
        with tempfile.TemporaryDirectory(prefix=".existing-label-", dir=out.parent) as directory:
            stage = Path(directory) / "packet"
            stage.mkdir(mode=0o700)
            predictions = stage / "predictions.tsv"
            write_predictions(predictions, rows, scores)
            receipt["artifacts"] = {"predictions": {
                **engineering.bind(predictions), "path": predictions.name,
                "records": len(rows) * len(MODES) * len(scores),
            }}
            receipt["wall_seconds"] = time.perf_counter() - started
            summary = stage / "receipt.json"
            summary.write_text(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
            publish_packet(stage, out)
        print(json.dumps({"status": receipt["status"], "receipt": str(out / "receipt.json")}))
        return 0
    except (OSError, RuntimeError, ValueError, KeyError, TypeError, pickle.UnpicklingError,
            subprocess.CalledProcessError) as exc:
        parser.exit(2, f"existing-label ablation failed: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
