"""Recheck G7 on one frozen training sample without writing VCFs or new labels."""

import argparse
import csv
import gzip
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pysam
from gate import ROSTER
from gc_columns import HISTORICAL, MANIFEST, labels
from gc_labels import COUNTER, corrected_counter
from selection import CHROMS, digest, encode, read_checked, require, write


def evidence(path):
    result = {}
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (
                (row["chrom"], int(row["pos"]), row["ref"], row["alt"]),
                row["label"],
            )
            require(key not in result, "duplicate key")
            result[key] = tuple(
                int(row[k])
                for k in ("alt_fragments", "ref_fragments", "alt_reads", "ref_reads")
            )
    return result


def compare(old, new, final):
    require(old.keys() == new.keys(), "different candidate sets")
    totals = {"all": Counter(), "train": Counter()}
    train = {f"chr{n}" for n in CHROMS["train"]}
    block = None
    for key in sorted(old):
        (chrom, pos, ref, alt), label = key
        if block is None or chrom != block[0] or pos - block[1] >= 100000:
            block = (chrom, pos)
        first = (chrom, pos) == block
        require(
            first or old[key] == new[key], "unexpected change away from block start"
        )
        require(
            (key in final) == (label != "Reference" or old[key][0] < 2),
            "original G7 mismatch",
        )
        for region in ["all", "train"] if chrom in train else ["all"]:
            c = totals[region]
            c["before"] += 1
            c["historical_final"] += int(key in final)
            if label != "Reference":
                continue
            c["reference"] += 1
            c["excluded_original"] += int(old[key][0] >= 2)
            c["excluded_corrected"] += int(new[key][0] >= 2)
            c["at_block_start"] += int(first)
            c["zero_reads_at_start"] += int(first and sum(old[key]) == 0)
            c["recovered_at_start"] += int(first and sum(new[key]) > 0)
            c["newly_excluded_snv"] += int(
                len(ref) == len(alt) == 1 and old[key][0] < 2 <= new[key][0]
            )
            c["unresolved_non_snv"] += int(len(ref) != 1 or len(alt) != 1)
    return totals


def run(args):
    s = HISTORICAL
    base = args.data / "dataset_v4_1"
    plan = json.loads(read_checked(base / "selection.json", ROSTER))
    require(
        s in plan["arms"]["all"] and s not in plan["valid"] + plan["test"],
        "outside training",
    )
    rows = csv.DictReader(
        read_checked(args.manifest, MANIFEST).decode().splitlines(), delimiter="\t"
    )
    (bam,) = [Path(row["bam_dt"]) for row in rows if row["sample_id"] == s]
    expected = "58a264993f326394bc69360956ede23b60113d7d4b5fc6f38f4c658acae78e41"
    require(digest(bam) == expected, "changed tumor source")
    # The published index predates the verified BAM. Build a private index.
    local = args.out / "tumor.bam"
    local.symlink_to(bam.resolve())
    pysam.index(str(local))
    pre = args.data / "dataset_v4/supplement_training" / (s + ".labels.vcf.gz")
    final = args.data / "dataset_v4/supplement_final" / pre.name
    original = args.data / "fragment_qc" / (s + ".tumor_dna.tsv.gz")
    require(
        digest(original)
        == "1489acf8764ef965b41f7a22888f3828b867b33c7396652bbc12d4f0fb1a07a7",
        "wrong fragment audit",
    )
    corrected = args.out / "corrected.tsv.gz"
    tool = args.out / "counter.py"
    corrected_counter(args.archive, tool)
    subprocess.run(
        [
            sys.executable,
            "-B",
            tool,
            "--vcf",
            pre,
            "--bam",
            local,
            "--sample-id",
            s,
            "--output",
            corrected,
        ],
        check=True,
    )
    old = evidence(original)
    kept = labels(final)
    require(
        old.keys() == labels(pre) and kept <= old.keys(), "missing fragment evidence"
    )
    result = {
        "schema": "gc.recount.1",
        "sample": s,
        "source": expected,
        "private_index": digest(args.out / "tumor.bam.bai"),
        "counter": COUNTER,
        "roster": ROSTER,
        "inputs": {
            str(p.relative_to(args.data)): digest(p) for p in (pre, final, original)
        },
        "counts": compare(old, evidence(corrected), kept),
        "corrected": digest(corrected),
        "fit_allowed": False,
    }
    print(write(args.out / "recount.json", encode(result)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("archive", "manifest", "out", "data"):
        parser.add_argument("--" + k, type=Path, required=True)
    run(parser.parse_args())
