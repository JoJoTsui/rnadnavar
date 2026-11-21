#!/usr/bin/env python3
"""Score a prepared normal-only intervention with a frozen native classifier."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from qualify_wes_alt2_engineering import bind, mutable_sources

SEEDS = (17, 41, 73)
ARMS = ("native_clone", "wgs_full") + tuple(f"wgs_cap{cap}_s{seed}" for seed in SEEDS for cap in (8, 20))
CLASSES = ("Reference", "Germline", "Somatic")
CHECKPOINT = "b20acafdcc50ff7fb9d376baf2cc91cc6c4eadb4423059fb06a975eed5a921dd"
PANEL = "fc186df10abe759aaacd2cb5683e200386bbb18f8e288d601205ebc41efac5c9"
LOGIT_TOLERANCE = 0.0001
NATIVE_MANIFESTS = (
    "fd9557abb1ba52c6936ac238ea1432ad8d695df07bcc4df0cb9ff1be0560845c",
    "6c33c2556380dd68ca15ff2714b3121e9a3c550fb9c7cd96993178f2284ae665",
)


def load(path, sha=None):
    raw = path.read_bytes()
    if sha is not None and hashlib.sha256(raw).hexdigest() != sha:
        raise ValueError(f"input checksum mismatch for {path}")
    return json.loads(raw)


def stream(directory, manifest, name):
    path = directory / name
    binding = bind(path, manifest["files"][name])
    with path.open("rb") as f:
        rows = list(map(json.loads, f))
    bind(path, binding["sha256"])
    return rows


def key(identity):
    return tuple(identity[name] for name in ("contig", "position", "ref", "alt"))


def selected(row, values, base):
    return values[row["occurrence_id"]] if row["occurrence_id"] in values else base[row["occurrence_id"]]


def check_normal_only(native, changed, clone, site_fields):
    roles = ("tumor_dna", "normal_dna", "tumor_rna")
    for field in site_fields:
        old, new = native[field], changed[field]
        if not clone and field != "reference_valid":
            old, new = old[[0, 2]], new[[0, 2]]
        if (old.dtype, old.shape, old.tobytes()) != (new.dtype, new.shape, new.tobytes()):
            raise ValueError(f"counterfactual changed a fixed array ({field})")
    for role in roles:
        if role == "normal_dna" and not clone:
            continue
        if native["modalities"][role].keys() != changed["modalities"][role].keys():
            raise ValueError(f"counterfactual changed the fixed fields for {role}")
        for field, old in native["modalities"][role].items():
            new = changed["modalities"][role][field]
            if (old.dtype, old.shape, old.tobytes()) != (new.dtype, new.shape, new.tobytes()):
                raise ValueError(f"counterfactual changed a fixed read array ({role}.{field})")
    if any(native[f] != changed[f] for f in ("variant_type", "length_delta")):
        raise ValueError("counterfactual changed the fixed variant type")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "native", "prepared", "code-root", "candidate-root", "checkpoint", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(args.code_root.resolve()), str((args.candidate_root / "tools").resolve())]
    import numpy as np
    import torch
    from numpy.core.multiarray import _reconstruct
    from evosomatic.packed_dataset_v2 import collate_packed_v2, move_to_device
    from evosomatic.phase2_v2 import Phase2PositionModel
    from evosomatic_calling.native import SITE_FIELDS, state_identity
    from evosomatic_calling.stages import sample_from_arrays

    torch.set_num_threads(2)
    for name in ("evosomatic.packed_dataset_v2", "evosomatic.phase2_v2"):
        if not Path(sys.modules[name].__file__).resolve().is_relative_to(args.code_root.resolve()):
            raise ValueError("model loaded outside requested optimization worktree")
    sources = mutable_sources(args.code_root.resolve())
    checkpoint = bind(args.checkpoint, CHECKPOINT)
    plan = load(args.panel, PANEL)
    panel = {tuple(row["allele"]): row for row in plan["rows"]}
    fdir, pdir = (args.native / name for name in ("features", "predictions"))
    fmanifest, pmanifest = (
        load(p / "manifest.json", digest) for p, digest in zip((fdir, pdir), NATIVE_MANIFESTS, strict=True)
    )
    config = load(fdir / "bundle.json", fmanifest["files"]["bundle.json"])
    if config["model"]["sha256"] != CHECKPOINT or pmanifest["prepared_identity_sha256"] != fmanifest["identity_sha256"]:
        raise ValueError("model or preparation differs from released native baseline")
    predictions = stream(pdir, pmanifest, "predictions.jsonl")
    records = stream(fdir, fmanifest, "records.jsonl")
    if (pmanifest["model_batch_size"] != 4 or len(records) != len(predictions)
            or not all(r["status"] == p["status"] == "SCORED" and r["occurrence_id"] == p["occurrence_id"]
                       and r["identity"] == p["identity"] for r, p in zip(records, predictions, strict=True))):
        raise ValueError("unexpected native candidate or original batch contract")
    panel_ids = {r["occurrence_id"]: panel[key(r["identity"])] for r in records if key(r["identity"]) in panel}
    if len(panel_ids) != 49 or len(panel) != len(panel_ids):
        raise ValueError("native panel is incomplete")

    with torch.serialization.safe_globals([_reconstruct, np.ndarray, np.dtype, type(np.dtype("uint32"))]):
        artifact = torch.load(args.checkpoint, map_location="cpu", weights_only=True, mmap=True)
    model = Phase2PositionModel(**config["model_config"]).to(args.device).eval()
    model.load_state_dict(artifact["model"], strict=True)
    del artifact
    before_state = state_identity(model)
    native_report = load(pdir / "report.json", pmanifest["files"]["report.json"])
    if before_state != native_report["model_state_before_sha256"]:
        raise ValueError("loaded parameter state differs from native checkpoint")

    manifest_path = args.prepared / "manifest.json"
    prepared_binding = bind(manifest_path)
    m = load(manifest_path, prepared_binding["sha256"])
    if (m["schema"] != "wes_alt2_normal_depth_features.v1" or m["status"] != "COMPLETE"
            or m["inputs"]["plan"]["sha256"] != PANEL
            or m["inputs"]["bundle"]["checkpoint"]["sha256"] != CHECKPOINT
            or m["inputs"]["native_feature_identity_sha256"] != fmanifest["identity_sha256"]):
        raise ValueError("prepared analogues use a different panel")
    prepared_rows = m["records"]
    if isinstance(prepared_rows, str):
        prepared_rows = stream(args.prepared, m, prepared_rows)
    if set(row["arm"] for row in prepared_rows) != set(ARMS):
        raise ValueError("counterfactual arm inventory differs")
    hashes = {}

    def read_sample(directory, row):
        path = directory / row["feature_file"]
        if path.resolve().parent != directory.resolve():
            raise ValueError("feature file is outside the declared artifact")
        if path not in hashes:
            hashes[path] = bind(path, row["feature_sha256"])
        if hashes[path]["sha256"] != row["feature_sha256"]:
            raise ValueError("conflicting feature shard digests")
        with np.load(path, allow_pickle=False) as arrays:
            return sample_from_arrays(row, arrays)

    batches = [records[i:i + 4] for i in range(0, len(records), 4)
               if any(row["occurrence_id"] in panel_ids for row in records[i:i + 4])]
    base = {r["occurrence_id"]: read_sample(fdir, r) for rows in batches for r in rows}
    concrete = {}
    for r in prepared_rows:
        identifier = r["occurrence_id"]
        pair = (r["arm"], identifier)
        if (identifier not in panel_ids or key(r["identity"]) != tuple(panel_ids[identifier]["allele"])
                or pair in concrete):
            raise ValueError("duplicate or misbound normal intervention record")
        sample = read_sample(args.prepared, r)
        check_normal_only(base[identifier], sample, pair[0] == "native_clone", SITE_FIELDS)
        concrete[pair] = sample
    if len(concrete) != len(panel_ids) * len(ARMS):
        raise ValueError("missing intervention sample")

    original = {r["occurrence_id"]: r for r in predictions}
    output = {}
    for arm in ("archive", *ARMS):
        values = {oid: sample for (name, oid), sample in concrete.items() if name == arm}
        rows = []
        for batch_rows in batches:
            batch = collate_packed_v2([{**selected(r, values, base), "label": 255, "__global_index": i}
                                       for i, r in enumerate(batch_rows)])
            batch.pop("label")
            with torch.inference_mode():
                logits = model(move_to_device(batch, args.device))["main_logits"].cpu()
            if not torch.isfinite(logits).all():
                raise ValueError("nonfinite logits")
            for r, raw in zip(batch_rows, logits.tolist(), strict=True):
                oid = r["occurrence_id"]
                decision = CLASSES[max(range(3), key=raw.__getitem__)]
                delta = max(abs(x-y) for x, y in zip(raw, original[oid]["main_logits"], strict=True))
                if arm in {"archive", "native_clone"} and (delta > LOGIT_TOLERANCE or decision != original[oid]["class"]):
                    raise ValueError(f"native parity failed for {arm} {oid}: max absolute logit difference {delta}")
                if oid in panel_ids:
                    counts = selected(r, values, base)["precap"][1].tolist()
                    rows.append({**panel_ids[oid], "occurrence_id": oid, "class": decision, "logits": raw,
                                 "somatic_margin": raw[2] - max(raw[:2]), "normal_precap": counts,
                                 "archived_abs_logit_delta": delta})
        output[arm] = rows

    every = {}
    for arm, rows in output.items():
        groups = Counter((r["group"], r["stratum"], r["class"]) for r in rows)
        every[arm] = [{"group": g, "stratum": s, "class": c, "count": n} for (g, s, c), n in sorted(groups.items())]
    if state_identity(model) != before_state or mutable_sources(args.code_root.resolve()) != sources:
        raise ValueError("released weights or optimization code changed during inference")
    for record in hashes.values():
        bind(Path(record["path"]), record["sha256"])
    result = {
        "schema": "wes_alt2_normal_depth_scores.v1", "checkpoint": checkpoint, "model_state": before_state,
        "code_root": str(args.code_root.resolve()), "code_head": subprocess.check_output(
            ["git", "-C", str(args.code_root), "rev-parse", "HEAD"], text=True).strip(),
        "code_sources": sources, "plan_sha256": PANEL, "prepared_manifest": bind(manifest_path, prepared_binding["sha256"]),
        "environment": {"python": sys.version.split()[0], "torch": str(torch.__version__), "device": args.device},
        "native_manifest_sha256": dict(zip(("features", "predictions"), NATIVE_MANIFESTS, strict=True)),
        "logit_tolerance": LOGIT_TOLERANCE, "groups": every, "arms": output,
    }
    with tempfile.TemporaryDirectory(prefix=".normal-depth-", dir=args.output.parent) as d:
        target = Path(d) / "receipt.json"
        target.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
        target.replace(args.output)


if __name__ == "__main__":
    main()
