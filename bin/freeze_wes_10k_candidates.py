#!/usr/bin/env python3
"""Assemble and exact-check the expanded cohort diagnostic candidate frame."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import file_digest, sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np

from package_wes_weak_reference import atomic_json, pinned_json


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def key(row):
    return row["sample_id"], row["CHROM"], int(row["POS"]), row["REF"], row["ALT"]


def scan_sample(source, requested):
    folder = Path(source["path"]) / "common_metadata"
    top = folder / "manifest.json"
    metadata = pinned_json(top, source["common_metadata_manifest_sha256"])
    verified = {}
    matches = set()
    for shard in metadata["shards"]:
        chrom = shard["chrom"]
        wants = requested.get(chrom)
        if not wants:
            continue
        file = folder / shard["path"] / "sites.npy"
        payload = file.read_bytes()
        digest = sha256(payload).hexdigest()
        if digest != shard["files"]["sites.npy"]["sha256"]:
            raise ValueError(f"physical shard digest differs for {file}")
        sites = np.load(BytesIO(payload), allow_pickle=False)
        if len(sites) != shard["sites"]:
            raise ValueError(f"physical shard count differs for {file}")
        positions = sorted({pos - 1 for pos, _, _ in wants})
        where = np.flatnonzero(np.isin(sites["raw_pos"], positions) | np.isin(sites["pos"], positions))
        for row in sites[where]:
            alleles = {
                (int(row[pos]) + 1, row[ref].decode(), row[alt].decode())
                for pos, ref, alt in (("raw_pos", "raw_ref", "raw_alt"), ("pos", "ref", "alt"))
            }
            matches.update((source["sample_id"], chrom, *hit) for hit in alleles & wants)
        verified[str(file)] = digest
    print(f"{source['sample_id']}: {len(verified)} cache shards, {len(matches)} overlaps", flush=True)
    return matches, verified


def main():
    parser = ArgumentParser(description=__doc__)
    for field in ("known_novelty", "germline_frame", "approved_manifest", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    if any(args.output.resolve() == path.resolve()
           for path in (args.known_novelty, args.germline_frame, args.approved_manifest)):
        parser.error("output must be separate from the inputs")
    expected_novelty = "d040a96a1bfad364b565742f08a845d83162328eeb0d29d165e48134528cad60"
    expected_germline = "f95e80d653fb0a958fb666a528c3d1b889fc28df39cdf2548408d292adcd899c"
    expected_pool = "73f1b19320dc10768d4b31dd817fad287fe9e2e677510368960e2211ff1e63d2"
    prior = pinned_json(args.known_novelty, expected_novelty)
    germline = pinned_json(args.germline_frame, expected_germline)
    pool = pinned_json(args.approved_manifest, expected_pool)
    if (prior["checkpoint_sha256"] != pool["checkpoint_sha256"]
            or prior["physical_novel_candidate_matches"] != 0
            or any(split["absent_candidates_found"] for split in prior["logical"].values())):
        raise ValueError("prior holdout membership must be verified")
    refs = {}
    for name, expected in prior["source_hashes"].items():
        path = Path(name)
        if not path.name.startswith("overlap-"):
            continue
        payload = path.read_bytes()
        if sha256(payload).hexdigest() != expected:
            raise ValueError(f"overlap source digest differs for {path}")
        for row in csv.DictReader(payload.decode().splitlines(), delimiter="\t"):
            if row["approved"] == "absent":
                ident = key(row)
                if ident in refs or row["ds"] != "RefCall":
                    raise ValueError("duplicate or incompatible RefCall entry")
                refs[ident] = row
    if len(refs) != 8408 or len(germline) != 2486:
        raise ValueError("source roster count differs from prior receipt")
    gl = {key(row): row for row in germline}
    if len(gl) != len(germline) or gl.keys() & refs.keys():
        raise ValueError("nomination strata overlap")
    cohort_path = Path(pool["cache_root"]) / "cohort_manifest.json"
    cohort = pinned_json(cohort_path, pool["source_sha256"][str(cohort_path)])
    sources = {row["sample_id"]: row for row in cohort["sources"]}
    requests = defaultdict(lambda: defaultdict(set))
    for sample, chrom, pos, ref, alt in gl:
        if sample in sources:
            requests[sample][chrom].add((pos, ref, alt))
    with ThreadPoolExecutor(max_workers=6) as workers:
        scans = list(workers.map(lambda s: scan_sample(sources[s], requests[s]), sorted(requests)))
    physical_matches = set().union(*(matches for matches, _ in scans))
    shards = {path: stamp for _, receipts in scans for path, stamp in receipts.items()}
    rows = []
    for source, lane in ((refs, "workflow_RefCall_raw_class_zero_omission"),
                         (gl, "workflow_GERMLINE_unapproved_nomination")):
        for (sample, chrom, pos, ref, alt), record in sorted(source.items()):
            if (sample, chrom, pos, ref, alt) in physical_matches:
                continue
            rows.append({"sample_id": sample, "donor_id": sample.rsplit("_", 1)[1],
                         "key": [chrom, pos, ref, alt], "nomination": lane,
                         "source_tumor_depth": int(record["DP"]),
                         "training_target": None, "biological_target": None})
    if len(rows) < 10000:
        raise ValueError(f"only {len(rows)} candidates after physical cache exclusions")
    atomic_json(args.output, {
        "reference": "GRCh38", "checkpoint_sha256": prior["checkpoint_sha256"],
        "kind": "unlabeled exact candidate roster", "counts": dict(Counter(r["nomination"] for r in rows)),
        "samples": len({r["sample_id"] for r in rows}), "donors": len({r["donor_id"] for r in rows}),
        "excluded_physical_overlap": len(physical_matches),
        "physical_shards_sha256": shards,
        "inputs_sha256": {"prior_novelty": expected_novelty, "germline_frame": expected_germline,
                          "approved_pool": expected_pool, "cache_cohort": digest(cohort_path)},
        "rows": rows,
    })
    print(len(rows), dict(Counter(r["nomination"] for r in rows)), len(shards), flush=True)


if __name__ == "__main__":
    main()
