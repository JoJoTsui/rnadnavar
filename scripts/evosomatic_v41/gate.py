"""Replay the historical G7 gate on authenticated train members with bounded workers."""

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from selection import digest, encode, read_checked, require, write

GATE = "830e41f000df68c61bcf513e88e6d9d550ecea9f999463ac28609d06ec2227a0"
ROSTER = "9ae46358b9db5bd6ae196b39772ddf50d2485dcfc925c0a466f275c528614f04"


def workers(n, cpus, gib):
    # Reserve one GiB for the driver and leave a GiB per concurrent VCF writer.
    count = min(n, cpus, gib - 1)
    require(count >= 1, "need a CPU and at least two GiB")
    return count


def run(args):
    roster = json.loads(read_checked(args.selection, ROSTER))
    ids = roster["arms"][args.arm]
    require(set(ids).isdisjoint(roster["valid"] + roster["test"]), "unapproved members")
    n = workers(len(ids), int(os.environ["JOB_CPUS"]), int(os.environ["JOB_GIB"]))
    read_checked(args.gate, GATE)
    root = args.out
    root.mkdir()
    inputs = root / "inputs"
    inputs.mkdir()
    v4 = args.data / "dataset_v4"
    final = v4 / "supplement_final"
    original = json.loads((final / "fragment_gate_summary.json").read_bytes())
    expected = [r for r in original["rows"] if r["sample_id"] in ids]
    require(
        len(expected) == len(ids) and [x["sample_id"] for x in expected] == sorted(ids),
        "missing reference",
    )
    hashes = {}
    for s in ids:
        for src in [
            args.data / "fragment_qc" / (s + ".tumor_dna.tsv.gz"),
            *(
                v4 / "supplement_training" / (s + ".labels.vcf.gz" + ext)
                for ext in ("", ".tbi")
            ),
        ]:
            hashes[src.name] = digest(src)
            (inputs / src.name).symlink_to(src.resolve())
    outputs = {
        s + ".labels.vcf.gz" + ext: digest(final / (s + ".labels.vcf.gz" + ext))
        for s in ids
        for ext in ("", ".tbi")
    }
    report = {
        "arm": args.arm,
        "gate": GATE,
        "roster": ROSTER,
        "inputs": hashes,
        "outputs": outputs,
        "runs": [],
    }
    for i in range(args.pairs or 1):
        order = ([n, 1] if i % 2 else [1, n]) if args.pairs else [n]
        for j, slots in enumerate(order):
            dst = root / f"result-{i}-{j}"
            dst.mkdir()
            start = time.monotonic()
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(args.gate),
                    "--workers",
                    str(slots),
                    "--supplement-dir",
                    str(inputs),
                    "--qc-dir",
                    str(inputs),
                    "--output-dir",
                    str(dst),
                ],
                check=True,
            )
            seconds = time.monotonic() - start
            summary = json.loads((dst / "fragment_gate_summary.json").read_bytes())
            require(
                summary["rows"] == expected
                and summary["samples"] == len(ids)
                and all(
                    summary[k] == sum(x[k] for x in expected)
                    for k in ("kept", "dropped")
                ),
                "count or label drift",
            )
            for name, h in outputs.items():
                require(digest(dst / name) == h, "VCF or index byte drift " + name)
            report["runs"].append(
                {
                    "workers": slots,
                    "seconds": seconds,
                    "kept": summary["kept"],
                    "dropped": summary["dropped"],
                }
            )
    require(
        digest(args.gate) == GATE
        and all(digest(inputs / f) == h for f, h in hashes.items()),
        "changed inputs",
    )
    print(write(root / "parity.json", encode(report)), report["runs"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data", "selection", "gate", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--arm", choices=["4", "12", "all"], required=True)
    parser.add_argument("--pairs", type=int, choices=range(6), default=0)
    run(parser.parse_args())
