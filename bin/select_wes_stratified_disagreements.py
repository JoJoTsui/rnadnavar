#!/usr/bin/env python3
"""Select new score-blind SNV leads from current-index canonical fit samples."""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import file_digest, sha256
from heapq import nsmallest
import json
from pathlib import Path

from package_wes_weak_reference import atomic_json


QUOTAS = {"refcall_ALT2": 96, "refcall_ALT_above_two": 48,
          "noconsensus_without_caller": 48, "germline": 48}
AUTOSOMES = {f"chr{n}" for n in range(2, 21)}
SEED = "v35-canonical-novel-disagreement-v1"


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def sample_rows(rows, quotas, seed):
    """Take the lowest (hash, key) ranks using bounded per-stratum buffers."""
    pools = {stratum: [] for stratum in quotas}
    totals = dict.fromkeys(quotas, 0)
    for stratum, key in rows:
        quota = quotas[stratum]
        totals[stratum] += 1
        if quota <= 0:
            continue
        encoded = json.dumps([seed, stratum, key], separators=(",", ":")).encode()
        pool = pools[stratum]
        pool.append((sha256(encoded).digest(), key))
        if len(pool) == 2 * quota:
            pools[stratum] = nsmallest(quota, pool)
    return {stratum: (totals[stratum], [key for _, key in nsmallest(quotas[stratum], pool)])
            for stratum, pool in pools.items()}


def source_stratum(row):
    if row["chrom"] not in AUTOSOMES or row["workflow"] != "NoConsensus" or row["kind"] != "SNV":
        return None
    caller, evidence = row["caller"], row["caller_filter_dp_ad"]
    if not caller:
        return "noconsensus_without_caller"
    if caller not in {"RefCall", "GERMLINE"} or "," in evidence:
        return None
    category, depth, alt = evidence.split(":")
    if category != caller or not depth.isdecimal() or not alt.isdecimal():
        return None
    depth, alt = int(depth), int(alt)
    if not 2 <= alt <= depth or depth < 20:
        return None
    if caller == "GERMLINE":
        return "germline"
    if alt == 2 and depth <= 39:
        return "refcall_ALT2"
    if alt > 2 and depth <= 39:
        return "refcall_ALT_above_two"
    return None


def select_sample(path, expected, alias, previous):
    if digest(path) != expected:
        raise ValueError(f"catalog checksum differs: {alias}")

    def eligible():
        with gzip.open(path, "rt", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                stratum = source_stratum(row)
                if stratum is not None:
                    key = row["chrom"], int(row["pos"]), row["ref"], row["alt"]
                    if key not in previous:
                        yield stratum, key

    selected = sample_rows(eligible(), QUOTAS, f"{SEED}:{alias}")
    if digest(path) != expected:
        raise ValueError(f"catalog changed during read: {alias}")
    rows = [{"sample_id": alias, "key": key, "nomination": stratum, "training_target": None}
            for stratum, (_, keys) in selected.items() for key in keys]
    if len(rows) != len({tuple(row["key"]) for row in rows}):
        raise ValueError(f"duplicate selected alleles: {alias}")
    return rows, {stratum: count for stratum, (count, _) in selected.items()}


def main():
    parser = ArgumentParser(description=__doc__)
    for field in ("census", "queue", "previous_scout", "previous_packet", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output must be a new JSON path")
    paths = [args.census / name for name in ("roster.json", "summary.json")]
    paths.extend((args.queue, args.previous_scout, args.previous_packet))
    payloads = {path: path.read_bytes() for path in paths}
    digests = {str(path): sha256(blob).hexdigest() for path, blob in payloads.items()}
    roster, summary, queue, scout, packet = map(json.loads, payloads.values())
    normalized_groups = [tuple(sorted(row["source_group"])) for row in roster["samples"]]
    aliases = [row["canonical_alias"] for row in roster["samples"]]
    if (roster["reference"] != "GRCh38" or packet["reference"] != "GRCh38"
            or len(normalized_groups) != len(set(normalized_groups))
            or len(aliases) != len(set(aliases))
            or any(alias not in group for alias, group in zip(aliases, normalized_groups, strict=True))):
        raise ValueError("invalid canonical source data")
    if summary["roster_sha256"] != digests[str(paths[0])]:
        raise ValueError("census and canonical roster disagree")
    by_alias = {r["sample"]["canonical_alias"]: r for r in summary["sample_receipts"]}
    tasks, denominators, rows = [], {}, []
    for sample in roster["samples"]:
        if sample["older_bam_indexes"] != 0:
            continue
        alias = sample["canonical_alias"]
        group = set(sample["source_group"])
        previous = {tuple(r["allele"]) for r in queue["records"] if r["sample_id"] in group}
        previous.update(tuple(r["key"]) for r in scout["records"] if r["alias"] in group)
        previous.update(tuple(r["key"]) for r in packet["records"] if r["sample_id"] in group)
        receipt = by_alias[alias]
        if receipt["sample"] != sample:
            raise ValueError(f"canonical receipt differs: {alias}")
        path = args.census / receipt["catalog"]
        digests[str(path)] = receipt["catalog_sha256"]
        tasks.append((path, receipt["catalog_sha256"], alias, previous))
    if not tasks:
        raise ValueError("no current-index fit samples")
    with ProcessPoolExecutor(max_workers=min(3, len(tasks))) as pool:
        futures = [pool.submit(select_sample, *task) for task in tasks]
        for task, future in zip(tasks, futures, strict=True):
            sample_rows_out, counts = future.result()
            rows.extend(sample_rows_out)
            denominators[task[2]] = counts
    atomic_json(args.output, {
        "reference": "GRCh38", "seed": SEED, "quotas": QUOTAS, "eligible_by_sample": denominators,
        "selected_by_stratum": dict(Counter(row["nomination"] for row in rows)), "rows": rows,
        "checkpoint_sha256": "b20acafdcc50ff7fb9d376baf2cc91cc6c4eadb4423059fb06a975eed5a921dd",
        "source_sha256": digests, "new_training_labels": 0,
    })


if __name__ == "__main__":
    main()
