"""Materialize the EvoSomatic STAR RNA policy for CVC without editing source BAMs."""

import argparse
import json
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pysam

from scripts.evosomatic_inputs import QUALITY_SHA, V5_SHA, save, sha256


def prepare_bam(source, dest, chroms, normalize):
    normalized = 0
    totals = {}
    with pysam.AlignmentFile(str(source), "rb", require_index=True) as src:
        expected = {s.contig: s.total for s in src.get_index_statistics()}
        with pysam.AlignmentFile(str(dest), "wb", template=src) as out:
            for chrom in chroms:
                n = 0
                for read in src.fetch(chrom):
                    if read.mapping_quality == 255:
                        read = normalize(read, rna=True)
                        normalized += read.mapping_quality == 60
                    out.write(read)
                    n += 1
                if n != expected[chrom]:
                    raise ValueError(
                        f"Input index count differs on {chrom}: {n} vs {expected[chrom]}"
                    )
                totals[chrom] = n
    pysam.quickcheck(str(dest))
    pysam.index(str(dest))
    with pysam.AlignmentFile(str(dest), "rb", require_index=True) as result:
        observed = {s.contig: s.total for s in result.get_index_statistics() if s.total}
        if observed != {c: n for c, n in totals.items() if n}:
            raise ValueError(f"RNA index failed readback for {dest}")
    return {
        "counts": totals,
        "normalized": normalized,
        "bam_sha256": sha256(dest),
        "bai_sha256": sha256(Path(str(dest) + ".bai")),
    }


def donor_job(job):
    from evosomatic.read_quality_filter import (
        QUALITY_POLICY_VERSION,
        canonical_alignment,
    )

    dest, role, source, chroms = job
    metadata = {
        "sample_id": dest.name,
        "split": role,
        "source": str(source),
        "source_bytes": source.stat().st_size,
        "source_bai_sha256": sha256(Path(str(source) + ".bai")),
        "quality_policy": QUALITY_POLICY_VERSION,
        "policy_sha256": QUALITY_SHA,
    }
    if dest.exists():
        record = json.loads((dest / "receipt.json").read_text())
        if any(record[k] != v for k, v in metadata.items()) or set(
            record["counts"]
        ) != set(chroms):
            raise ValueError(f"RNA provenance mismatch in {dest}")
        sha256(dest / "tumor_rna.bam", record["bam_sha256"])
        sha256(dest / "tumor_rna.bam.bai", record["bai_sha256"])
        return record
    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=f".{dest.name}-") as tmp:
        stage = Path(tmp) / "assay"
        stage.mkdir()
        record = metadata | prepare_bam(
            source, stage / "tumor_rna.bam", chroms, canonical_alignment
        )
        if not record["normalized"]:
            raise ValueError(f"No verified unique STAR reads found for {dest.name}")
        save(stage / "receipt.json", record)
        stage.rename(dest)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", type=Path)
    parser.add_argument("pileup", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    sha256(args.pileup / "evosomatic/read_quality_filter.py", QUALITY_SHA)
    sys.path.insert(0, str(args.pileup.resolve()))
    args.output.mkdir(parents=True, exist_ok=True)
    jobs = []
    for split in ("valid", "train"):
        source = args.datasets / f"model-inputs-v3/development/seq2neo_v5_{split}.json"
        sha256(source, V5_SHA[split])
        doc = json.loads(source.read_text())
        for row in doc["samples"]:
            jobs.append(
                (
                    args.output / row["sample_id"],
                    split,
                    Path(row["tumor_rna"]),
                    doc["chromosomes"],
                )
            )
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, record in enumerate(pool.map(donor_job, jobs), 1):
            print(
                i,
                record["split"],
                sum(record["counts"].values()),
                record["normalized"],
                flush=True,
            )


if __name__ == "__main__":
    main()
