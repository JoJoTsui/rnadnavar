#!/usr/bin/env python3
"""Score unknown supplemental alleles on immutable EvoSomatic ACP stages."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from time import monotonic
import subprocess

import numpy as np
import polars as pl
import torch
from evosomatic.deferred_phase1_v1 import DENSE_FIELDS, MODALITIES, DeferredStage
from evosomatic.packed_dataset_v2 import collate_packed_v2, move_to_device
from evosomatic.phase1_v2 import CandidateRecord
from evosomatic.phase2_v2 import Phase2PositionModel

KEY = ("chrom", "pos", "ref", "alt")
CLASSES = ("Reference", "Germline", "Somatic")
NATIVE = ("GERMLINE", "RefCall")


def digest(path):
    from hashlib import file_digest
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def unknown_population(ledger):
    return pl.read_parquet(ledger).filter(
        pl.col("weak_target").is_null()
        & ~pl.col("native_caller_filter").is_in(NATIVE).fill_null(False)
    ).select(KEY)


def decode_group(task, wanted):
    path, entry, sample = task
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != entry["sha256"]:
        raise ValueError(f"Staged group checksum mismatch: {path}")
    with np.load(BytesIO(raw), allow_pickle=False) as group:
        keys = [tuple(json.loads(key)) for key in group["keys"]]
        if len(keys) != entry["sites"]:
            raise ValueError(f"Staged group count mismatch: {path}")
        picked = [(index, key) for index, key in enumerate(keys) if key in wanted]
        if not picked:
            return []
        dense = {name: group[name] for name in DENSE_FIELDS}
        reads = {name: group[name] for name in MODALITIES}
        offsets = {name: group[f"{name}_offsets"] for name in MODALITIES}
        output = []
        for i, key in picked:
            candidate = CandidateRecord(sample, *key, None, None)
            record = {name: values[i] for name, values in dense.items()}
            record.update(variant_type=int(candidate.variant_type),
                          length_delta=candidate.length_delta, label=-100, audit={})
            record["modalities"] = {}
            for role in MODALITIES:
                rows = reads[role][offsets[role][i]:offsets[role][i + 1]]
                record["modalities"][role] = {
                    ("differs_ref" if field == "differs_from_ref" else field):
                        rows[field].astype(np.int32 if field == "insert_size" else np.uint8,
                                           copy=False)
                    for field in rows.dtype.names
                }
            output.append((key, record))
    return output


def score(model, data, device):
    batch = collate_packed_v2([row for _, row in data])
    batch.pop("label")
    with torch.inference_mode():
        logits = model(move_to_device(batch, device))["main_logits"].float().cpu().numpy()
    if logits.shape != (len(data), len(CLASSES)) or not np.isfinite(logits).all():
        raise ValueError("Invalid teacher scores")
    return [(*key, *map(float, values))
            for (key, _), values in zip(data, logits, strict=True)]


def score_sample(model, entry, ledger, batch_size, readers, device):
    stage = DeferredStage(entry["stage"])
    if (stage.manifest_sha256 != entry["stage_manifest_sha256"]
            or stage.sample_id != entry["sample"]):
        raise ValueError("Teacher inputs differ from frozen sample stage")
    requested = unknown_population(ledger)
    wanted = {(chrom, pos - 1, ref, alt) for chrom, pos, ref, alt in requested.iter_rows()}
    if len(wanted) != len(requested):
        raise ValueError("Duplicate teacher candidate key")
    tasks = [(stage.root / f"group_{i:07d}.npz", row, stage.sample_id)
             for i, row in enumerate(stage.inventory)]
    pending = []
    results = []
    if wanted:
        with ThreadPoolExecutor(max_workers=readers) as pool:
            for start in range(0, len(tasks), readers * 4):
                group_tasks = tasks[start:start + readers * 4]
                for block in pool.map(lambda task: decode_group(task, wanted), group_tasks):
                    pending.extend(block)
                    while len(pending) >= batch_size:
                        results.extend(score(model, pending[:batch_size], device))
                        del pending[:batch_size]
        if pending:
            results.extend(score(model, pending, device))
    if len(results) != len(wanted) or {row[:4] for row in results} != wanted:
        raise ValueError("Teacher scores do not cover the exact requested alleles")
    return pl.DataFrame(
        [(chrom, pos + 1, ref, alt, *values) for chrom, pos, ref, alt, *values in results],
        schema=dict(zip((*KEY, "logit_reference", "logit_germline", "logit_somatic"),
                        (pl.String, pl.Int64, pl.String, pl.String, pl.Float32, pl.Float32, pl.Float32),
                        strict=True)), orient="row",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("cohort", "ledger", "checkpoint", "bundle", "out"):
        p.add_argument(f"--{name}", type=Path, required=True)
    p.add_argument("--checkpoint-sha256", required=True)
    p.add_argument("--bundle-sha256", required=True)
    p.add_argument("--evosomatic", type=Path, required=True)
    p.add_argument("--device", default="cuda")
    p.add_argument("--batch-size", type=int, default=32)
    p.add_argument("--readers", type=int, default=4)
    p.add_argument("--sample")
    args = p.parse_args()
    if args.batch_size < 1 or args.readers < 1:
        p.error("batch size and readers must be positive")
    torch.set_num_threads(1)
    cohort = json.loads(args.cohort.read_text())
    ledger = json.loads(args.ledger.read_text())
    if args.sample and args.sample not in {row["sample"] for row in cohort["stages"]}:
        p.error("the requested sample is outside the frozen cohort")
    git_revision = subprocess.check_output(["git", "-C", str(args.evosomatic), "rev-parse", "HEAD"], text=True).strip()
    required = {"checkpoint": digest(args.checkpoint), "bundle": digest(args.bundle),
                "cohort": digest(args.cohort), "candidate_ledger": digest(args.ledger),
                "scoring_code": digest(Path(__file__)), "evosomatic_revision": git_revision,
                "torch": str(torch.__version__), "cuda": torch.version.cuda,
                "device": args.device, "batch_size": args.batch_size, "precision": "fp32"}
    if (required["checkpoint"] != args.checkpoint_sha256
            or required["bundle"] != args.bundle_sha256
            or required["cohort"] != ledger["tensor_receipt_sha256"]):
        raise ValueError("Teacher checkpoint or cohort checksum mismatch")
    model = Phase2PositionModel(**json.loads(args.bundle.read_text())["model_config"])
    model.load_state_dict(torch.load(args.checkpoint, map_location="cpu", weights_only=False)["model"],
                          strict=True)
    model.eval().to(args.device)
    args.out.mkdir(parents=True, exist_ok=True)
    for entry in cohort["stages"]:
        sample = entry["sample"]
        if args.sample and sample != args.sample:
            continue
        source = ledger["sample_ledgers"][sample]
        path = args.ledger.parent / source["path"]
        if digest(path) != source["sha256"]:
            raise ValueError(f"Candidate ledger checksum mismatch: {sample}")
        target = args.out / f"{sample}.parquet"
        receipt = args.out / f"{sample}.json"
        if receipt.exists():
            old = json.loads(receipt.read_text())
            if (old["inputs"] != required or old["table_sha256"] != digest(target)
                    or old["candidate_ledger_sha256"] != source["sha256"]):
                raise ValueError(f"Teacher resume state mismatch: {sample}")
            continue
        start = monotonic()
        table = score_sample(model, entry, path, args.batch_size, args.readers, args.device)
        partial = target.with_suffix(".tmp")
        table.write_parquet(partial)
        partial.replace(target)
        temp = receipt.with_suffix(".tmp")
        temp.write_text(json.dumps({"sample": sample, "rows": len(table), "inputs": required,
                                    "candidate_ledger_sha256": source["sha256"],
                                    "table_sha256": digest(target)}) + "\n")
        temp.replace(receipt)
        print(sample, len(table), round(monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    main()
