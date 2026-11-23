#!/usr/bin/env python3
"""Join frozen workflow omissions to exact emissions in the raw DeepSomatic archive."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile, TemporaryFile


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024**2), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_bound_json(path, hashes):
    payload = path.read_bytes()
    hashes[str(path)] = hashlib.sha256(payload).hexdigest()
    return json.loads(payload)


def index_rows(rows):
    index = {}
    for row in rows:
        chrom, pos, ref, alt = row["key"]
        if not chrom or type(pos) is not int or pos < 1 or ref == alt or any(
            base not in ("A", "C", "G", "T") for base in (ref, alt)
        ):
            raise ValueError(f"Expected an exact SNV: {row['key']}")
        key = (row["sample_id"], chrom, pos, ref, alt)
        if key in index:
            raise ValueError(f"Duplicate frozen key: {key}")
        index[key] = row
    return index


def scan_shard(decoder, shard, starts):
    path = Path(shard["path"])
    before = path.stat()
    if before.st_size != shard["size"]:
        raise ValueError(f"File size differs from inventory: {path}")
    digest = hashlib.sha256()
    with path.open("rb") as source, TemporaryFile() as decoded, TemporaryFile() as summary:
        with subprocess.Popen(
            [str(decoder), "/dev/stdin"], stdin=subprocess.PIPE, stdout=decoded, stderr=summary
        ) as process:
            with process.stdin:
                for chunk in iter(lambda: source.read(1024**2), b""):
                    digest.update(chunk)
                    process.stdin.write(chunk)
            status = process.wait()
        summary.seek(0)
        message = summary.read().decode()
        if status:
            raise ValueError(f"Decoder failed for {path}: {message}")
        counts = [int(field) for field in message.split()]
        if (
            len(counts) != 7
            or counts[0] != shard["examples"]
            or sum(counts[1:4]) != counts[0]
            or sum(counts[4:]) != counts[0]
        ):
            raise ValueError(f"Unexpected decoder counts for {path}: {counts}")
        decoded.seek(0)
        hits = defaultdict(Counter)
        total = 0
        for line in decoded:
            chrom, position, ref, selected_alts, label = line.decode().strip().split("\t")
            start = (chrom, int(position))
            total += 1
            if start in starts:
                hits[start][(ref, selected_alts.removesuffix(","), int(label))] += 1
        if total != counts[0]:
            raise ValueError(f"Decoder output count differs from inventory for {path}")
    after = path.stat()
    fields = ("st_dev", "st_ino", "st_mtime_ns", "st_size")
    if any(getattr(before, field) != getattr(after, field) for field in fields):
        raise ValueError(f"Source changed during decode: {path}")
    receipt = {
        "sample_id": shard["sample_id"],
        "task": shard["task"],
        "path": str(path),
        "records": total,
        "compressed_bytes": before.st_size,
        "mtime_ns": before.st_mtime_ns,
        "sha256": digest.hexdigest(),
    }
    return receipt, hits


def classify(hits, ref, alt):
    labels = Counter()
    for (raw_ref, raw_alt, label), count in hits.items():
        if (raw_ref, raw_alt) == (ref, alt):
            labels[label] += count
    state = "exact_single_alt" if labels else "other_at_start" if hits else "no_start"
    return state, labels


def check_prior_state(prior, state, key):
    if prior not in {"exact", "absent", "unscanned"}:
        raise ValueError(f"Unknown prior archive state for {key}: {prior}")
    if prior != "unscanned" and (prior == "exact") != (state == "exact_single_alt"):
        raise ValueError(f"Exact emission conflicts with prior measurement: {key}")


def run(frame_path, review_path, inventory_path, decoder, workers):
    hashes = {}
    frame = read_bound_json(frame_path, hashes)
    review = read_bound_json(review_path, hashes)
    inventory = read_bound_json(inventory_path, hashes)
    reference = Path(inventory["reference"])
    if (
        frame["reference"] != "GRCh38"
        or review["reference"] != "GRCh38"
        or "GRCh38" not in reference.parts
        or reference.name != "Homo_sapiens_assembly38.fasta"
    ):
        raise ValueError("GRCh38 required for the exact cohort join")
    hashes[str(decoder)] = sha256(decoder)
    candidates = index_rows(frame["candidates"])
    selected = index_rows(review["score_blind_selected_rows"])
    if not candidates or not selected or selected.keys() - candidates.keys():
        raise ValueError("Review selection must be a nonempty subset of the omission frame")
    for key, row in selected.items():
        if row["archive_state"] != candidates[key]["archive_state"]:
            raise ValueError(f"Frozen review disagrees with prior archive state: {key}")
    starts = defaultdict(set)
    for sample, chrom, pos, _, _ in candidates:
        starts[sample].add((chrom, pos))
    shards = sorted(
        (
            shard for shard in inventory["shards_provenance"]
            if shard["sample_id"] in starts
        ),
        key=lambda shard: (shard["sample_id"], shard["task"]),
    )
    expected = [(sample, task) for sample in sorted(starts) for task in range(4)]
    if [(shard["sample_id"], shard["task"]) for shard in shards] != expected:
        raise ValueError("Each sampled alias must have exactly four archive shard entries")
    if len({shard["path"] for shard in shards}) != len(shards):
        raise ValueError("An archive path is repeated in the inventory")

    emissions = defaultdict(Counter)
    receipts = []

    def decode(shard):
        return scan_shard(decoder, shard, starts[shard["sample_id"]])

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for receipt, hits in pool.map(decode, shards):
            sample = receipt["sample_id"]
            receipts.append(receipt)
            for start, records in hits.items():
                emissions[sample, *start].update(records)
            print(f"Verified {len(receipts)}/{len(shards)} shards", flush=True)

    rows = []
    for key, candidate in candidates.items():
        sample, chrom, pos, ref, alt = key
        hits = emissions.get((sample, chrom, pos), {})
        state, labels = classify(hits, ref, alt)
        check_prior_state(candidate["archive_state"], state, key)
        score = selected.get(key, {}).get("score") or {}
        rows.append({
            **candidate,
            "raw_state": state,
            "raw_exact_labels": dict(labels),
            "raw_records_at_start": sum(hits.values()),
            "in_review": key in selected,
            "review_prediction": score.get("prediction"),
            "review_stage": score.get("stage"),
        })
    return {
        "reference": "GRCh38",
        "input_sha256": hashes,
        "shards": receipts,
        "rows": rows,
        "labels_admitted": 0,
        "training_authorized": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("frame", "review", "inventory", "decoder", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error(f"Output already exists: {args.output}")
    result = run(args.frame, args.review, args.inventory, args.decoder.resolve(), args.workers)
    with NamedTemporaryFile(mode="w", dir=args.output.parent, delete=False) as staged:
        temp_path = Path(staged.name)
        try:
            json.dump(result, staged, indent=2, sort_keys=True)
            staged.write("\n")
            staged.close()
            os.link(temp_path, args.output)
        finally:
            temp_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
