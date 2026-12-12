"""Verify all six original FASTQs per pilot donor before creating Seq2Neo input sheets."""

import argparse
import csv
import hashlib
import io
import json
import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from selection import encode, read_checked, require, write

ROSTER = "4e2c78424e2523a29fd00f04340e1e3fef61fba8eb7bd80991e6d104dddac8e9"
ASSAYS = ("DN", "DT", "RT")


def pilot(path):
    plan = json.loads(read_checked(path, ROSTER))
    members = plan["allocation"]["pilot"]
    require(
        len(members) == 2 and set(members) == plan["pilot_inputs"].keys(),
        "unexpected pilot",
    )
    return {f"GC{i:02d}": plan["pilot_inputs"][p] for i, p in enumerate(members, 1)}


def verify(mate):
    path = Path(mate["path"])
    md5 = hashlib.md5(usedforsecurity=False)
    sha = hashlib.sha256()
    size = 0
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            size += len(block)
            sha.update(block)
            md5.update(block)
    require(
        size == mate["bytes"] and md5.hexdigest() == mate["md5"],
        "source FASTQ failed MD5 or size check",
    )
    return sha.hexdigest()


def sheet(sample, assays):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["patient", "status", "sample", "lane", "fastq_1", "fastq_2"])
    require(set(assays) == set(ASSAYS), "missing assay")
    for status, k in enumerate(ASSAYS):
        r1, r2 = assays[k]
        writer.writerow([sample, status, sample + k, "LX", r1["path"], r2["path"]])
    return out.getvalue().encode()


def stage(roster, out):
    started = time.monotonic()
    members = pilot(roster)
    files = [m for assays in members.values() for key in ASSAYS for m in assays[key]]
    count = min(int(os.environ["JOB_CPUS"]), 6)
    with ThreadPoolExecutor(count) as pool:
        hashes = list(pool.map(verify, files))
    require(len(set(hashes)) == len(hashes) == 12, "repeated read file")
    out.mkdir()
    sheets = {
        s: write(out / (s + ".csv"), sheet(s, assays)) for s, assays in members.items()
    }
    receipt = {
        "schema": "gc.raw.1",
        "roster": ROSTER,
        "sheets": sheets,
        "fit_allowed": False,
        "sha256": dict(zip((Path(x["path"]).name for x in files), hashes, strict=True)),
        "total_bytes": sum(x["bytes"] for x in files),
        "seconds": time.monotonic() - started,
        "workers": count,
    }
    print(
        write(out / "inputs.json", encode(receipt)),
        len(files),
        receipt["total_bytes"],
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roster", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    stage(args.roster, args.out)
