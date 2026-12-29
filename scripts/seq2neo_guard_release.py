"""Derive the repeat-guarded VCF release from the pinned DNA comparison."""

import argparse
import csv
import gzip
import json
import os
import shutil
from collections import Counter, defaultdict
from pathlib import Path

import pysam

from scripts.evosomatic_inputs import save, sha256
from scripts.seq2neo_refine_inputs import V5, labeled_rows
from scripts.seq2neo_refine_readback import LEDGER_COLUMNS, verify_partition
from scripts.seq2neo_refine_release import CHECKS as PRIMARY_CHECKS
from scripts.seq2neo_refine_release import DATA as PRIMARY
from scripts.seq2neo_repeat_guard import (
    CHECKS,
    DATA,
    VERSION,
    disposition,
    repeat_end,
    verify_masks,
    write_mask,
)
from scripts.verify_seq2neo_refinement import INDEX_SHA, PARTITION_SHA, verify_release


def capture_intervals(path: Path):
    result: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            c, left, right = line.split()[:3]
            start, end = int(left), int(right)
            if not 0 <= start < end or (result[c] and start < result[c][-1][0]):
                raise ValueError("Invalid or unsorted training capture")
            if result[c] and start <= result[c][-1][1]:
                result[c][-1] = result[c][-1][0], max(result[c][-1][1], end)
            else:
                result[c].append((start, end))
    return result


def guard_donor(source, previous, genome, capture, vcf, withheld, blocked, ledger):
    """Filter the complete ledger in one pass over fixed, original donor spans."""
    with gzip.open(previous, "rt") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    spans = []
    for row in rows:
        c, p = row["chrom"], int(row["pos0"])
        end = repeat_end(genome, c, p, row["ref"], row["alt"])
        spans.append((c, p, end))
    reasons = disposition(spans, capture)
    held = []
    with (
        pysam.BGZFile(str(vcf), "w", index=None) as out,
        pysam.BGZFile(str(ledger), "w", index=None) as log,
        gzip.open(source, "rb") as header,
    ):
        for line in header:
            if line.startswith(b"#CHROM"):
                out.write(f"##seq2neo_subset={VERSION}\n".encode())
                out.write(line)
                break
            out.write(line)
        log.write(("\t".join([*LEDGER_COLUMNS, "end0"]) + "\n").encode())
        for ((c, p, r, a), label, raw), row, why, span in zip(
            labeled_rows(source), rows, reasons, spans, strict=True
        ):
            if [row[f] for f in LEDGER_COLUMNS[:5]] != [c, str(p), r, a, label]:
                raise ValueError("Comparison ledger is out of order")
            if row["decision"] == "KEEP" and why != ".":
                row.update(decision="HOLD", reasons=why)
            if row["decision"] == "KEEP":
                out.write(raw.encode())
            else:
                held.append(span)
            log.write(
                (
                    "\t".join([*(row[f] for f in LEDGER_COLUMNS), str(span[2])]) + "\n"
                ).encode()
            )
    pysam.tabix_index(str(vcf), preset="vcf")
    write_mask(withheld, held)
    write_mask(blocked, spans)
    counts = verify_partition(source, vcf, ledger)
    bases, total = verify_masks(ledger, withheld, blocked)
    return counts, bases, total


def stage(catalog: Path, comparison: Path, destination: Path):
    """Keep the comparison immutable. Build only from a complete primary snapshot."""
    original = comparison / PRIMARY
    prior = comparison / PRIMARY_CHECKS
    verify_release(catalog, original, prior)
    version = json.loads((original / "INDEX.json").read_text())
    record = json.loads((original / "seq2neo/train.json").read_text())
    for name, pin in version["generator_sha256"].items():
        sha256(Path(__file__).with_name(name), pin)
    sha256(Path(version["reference"]), version["reference_sha256"])
    root, audit = destination / DATA, destination / CHECKS
    destination.mkdir(mode=0o700)
    for name in ("train", "withheld", "reference_exclusion"):
        (root / "seq2neo" / name).mkdir(parents=True)
    (audit / "ledgers").mkdir(parents=True)
    bed = record["capture_bed"]
    shutil.copyfile(original / bed, root / bed)
    sha256(root / bed, version["sha256"][bed])
    capture = capture_intervals(root / bed)
    totals = {part: Counter() for part in ("source", "retained", "withheld")}
    samples = {}
    with pysam.FastaFile(version["reference"]) as genome:
        for s in record["samples"]:
            tag = s["tag"]
            vcf = s["truth_vcf"]
            source = catalog / V5 / vcf
            sha256(source, s["source_sha256"])
            withheld = s["withheld_bed"]
            blocked = f"seq2neo/reference_exclusion/{tag}.bed.gz"
            log = f"ledgers/{tag}.tsv.gz"
            counts, bases, total = guard_donor(
                source,
                prior / log,
                genome,
                capture,
                root / vcf,
                root / withheld,
                root / blocked,
                audit / log,
            )
            if (
                counts["source"] != s["source_class_counts"]
                or min(counts["retained"].values()) <= 0
            ):
                raise ValueError("Missing source alleles or empty class")
            for part, classes in counts.items():
                totals[part].update(classes)
            s.update(
                truth_vcf_sha256=sha256(root / vcf),
                truth_tbi_sha256=sha256(root / (vcf + ".tbi")),
                withheld_bed_sha256=sha256(root / withheld),
                withheld_tbi_sha256=sha256(root / (withheld + ".tbi")),
                reference_exclusion_bed=blocked,
                reference_exclusion_bed_sha256=sha256(root / blocked),
                reference_exclusion_tbi_sha256=sha256(root / (blocked + ".tbi")),
                class_counts=counts["retained"],
                withheld_counts=counts["withheld"],
            )
            samples[tag] = dict(
                counts=counts,
                ledger_sha256=sha256(audit / log),
                held_bases=bases,
                protected_bases=total,
            )
    if totals["retained"] != {"Germline": 498142, "Somatic": 4383}:
        raise ValueError("Repeat audit and VCF inventory disagree")
    record.update(
        version=VERSION,
        class_counts=totals["retained"],
        withheld_counts=totals["withheld"],
    )
    policy = {
        **version["policy"],
        "unknown": "All omissions are unknown. Withheld BEDs block all equivalent positions of excluded alleles.",
        "reference": "No negatives supplied. Before any future negative supervision, exclude overlaps with the donor reference_exclusion_bed across every equivalent position. It protects all original positives. Never apply it to positive supervision.",
    }
    record["policy"] = policy
    save(root / "seq2neo/train.json", record)
    for file in ("seq2neo_repeat_guard.py", "seq2neo_guard_release.py"):
        version["generator_sha256"][file] = sha256(Path(__file__).with_name(file))
    files = {
        str(p.relative_to(root)): sha256(p) for p in root.rglob("*") if p.is_file()
    }
    if len(files) != 29 * 6 + 2:
        raise ValueError("Missing data or index")
    version.update(
        version=VERSION,
        checks=CHECKS,
        comparison_sha256=INDEX_SHA,
        policy=policy,
        sha256=files,
        statistics=totals,
    )
    save(root / "INDEX.json", version)
    save(
        audit / "partition.json",
        dict(
            samples=samples,
            totals=totals,
            dataset_sha256=sha256(root / "INDEX.json"),
            primary_partition_sha256=PARTITION_SHA,
        ),
    )
    print("Guarded", json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    stage(args.catalog, args.comparison, args.destination)
