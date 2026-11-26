"""Replay candidate template evidence independently of the nomination observer."""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import os
from pathlib import Path

import pysam

from build_wes_germline_review import bind, read, sha
from wes_germline_label_evidence import germline_evidence_reason


def trusted_read(record, paired=True):
    return (not record.flag & 0xF04
            and (not paired or (record.is_proper_pair and record.is_paired and not record.mate_is_unmapped))
            and record.mapping_quality >= 20
            and record.query_sequence and record.query_qualities is not None)


def observations(bam, allele, fasta, *, paired=True):
    chrom, pos, ref, alt = allele
    center = pos - 1
    if len(ref) == len(alt) == 1:
        start, end = center, center + 1
        expected_ref, expected_alt = ref, alt
        if fasta.fetch(chrom, start, end).upper() != ref:
            raise ValueError("SNV reference mismatch")
        entries = (
            (item.alignment, (item.query_position,))
            for pile in bam.pileup(chrom, start, end, truncate=True, stepper="nofilter",
                                   min_base_quality=0, ignore_overlaps=False, ignore_orphans=False,
                                   compute_baq=False, max_depth=1000000)
            for item in pile.pileups if not (item.is_del or item.is_refskip))
    else:
        start, end = center - 8, center + len(ref) + 8
        expected_ref = fasta.fetch(chrom, start, end).upper()
        if expected_ref[8:8 + len(ref)] != ref:
            raise ValueError("Indel reference mismatch")
        expected_alt = expected_ref[:8] + alt + expected_ref[8 + len(ref):]
        entries = ((record, spanning_query(record, start, end))
                   for record in bam.fetch(chrom, start, end) if trusted_read(record, paired))
    templates = defaultdict(list)
    for record, positions in entries:
        if not positions or not trusted_read(record, paired):
            continue
        if min(record.query_qualities[q] for q in positions) < 20:
            continue
        sequence = "".join(record.query_sequence[q] for q in positions)
        if set(sequence) - set("ACGT"):
            continue
        rg = record.get_tag("RG") if record.has_tag("RG") else None
        if not record.query_name or record.query_name == "*":
            raise ValueError("Read lacks a template name")
        templates[rg, record.query_name].append((sequence, record.is_reverse))
    result = Counter(depth=len(templates), ref=0, alt=0)
    directions = set()
    for group in templates.values():
        bases = {seq for seq, _ in group}
        if bases == {expected_ref}:
            result["ref"] += 1
        elif bases == {expected_alt}:
            result["alt"] += 1
            directions.update(reverse for _, reverse in group)
    result["alt_orientations"] = len(directions)
    return result


def spanning_query(record, start, end):
    """Extract query positions for a two-anchor haplotype using aligned pairs."""
    left = right = False
    positions = []
    previous_ref = None
    for query, ref, op in record.get_aligned_pairs(with_cigar=True):
        if ref is None:
            if op == 1 and previous_ref is not None and start <= previous_ref < end - 1:
                positions.append(query)
            continue
        previous_ref = ref
        if not start <= ref < end:
            continue
        if op == 3:
            return None
        if query is not None:
            positions.append(query)
            left |= ref == start
            right |= ref == end - 1
    return positions if left and right else None


def select(rows, per_group, seed):
    groups = defaultdict(list)
    for row in rows:
        priority = hashlib.sha256(json.dumps((seed, row["sample"], row["allele"])).encode()).digest()
        groups[row["kind"]].append((priority, row))
    return [row for group in groups.values() for _, row in sorted(group, key=lambda item: item[0])[:per_group]]


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--per-group", type=int, default=8)
    parser.add_argument("--seed", type=int, default=9131)
    args = parser.parse_args()
    summary_path = args.review / "summary.json"
    review = read(summary_path)
    pins = {}
    source_path, = [Path(name) for name in review["source_sha256"]
                    if Path(name).name == "all44-screen.json"]
    sources = {row["sample_id"]: row["sources"] for row in
               bind(source_path, review["source_sha256"][str(source_path)], pins)["samples"]}
    ledger_path, = [Path(name) for name in review["source_sha256"]
                    if Path(name).name == "complete.json"]
    ledger = bind(ledger_path, review["source_sha256"][str(ledger_path)], pins)
    variants = []
    totals = Counter()
    with pysam.FastaFile(ledger["reference"]) as fasta:
        for sample, info in sorted(review["sample_receipts"].items()):
            path = args.review / f"{sample}.json"
            rows = bind(path, info["sha256"], pins)["rows"]
            if len(rows) != info["proposed"] or any(row["sample"] != sample for row in rows):
                raise ValueError("Candidate review rows differ from the sample receipt")
            alignment = sources[sample]
            for role in ("normal", "tumor"):
                source = alignment[role]
                bam = Path(source["bam"]).stat()
                if [bam.st_ino, bam.st_size, bam.st_mtime_ns] != source["stat"]:
                    raise ValueError("Alignment no longer matches audit evidence")
                bind(Path(source["index"]), source["index_sha256"], pins)
            with pysam.AlignmentFile(alignment["normal"]["bam"],
                                     index_filename=alignment["normal"]["index"]) as normal, \
                 pysam.AlignmentFile(alignment["tumor"]["bam"],
                                     index_filename=alignment["tumor"]["index"]) as tumor:
                for row in select(rows, args.per_group, args.seed):
                    allele = row["allele"]
                    n, t = observations(normal, allele, fasta), observations(tumor, allele, fasta)
                    counts = dict(normal_depth=n["depth"], normal_ref=n["ref"], normal_alt=n["alt"],
                                  normal_alt_orientations=n["alt_orientations"],
                                  tumor_depth=t["depth"], tumor_alt=t["alt"])
                    reason = germline_evidence_reason(**counts, population_af=row["population_af"])
                    exact = counts == row["template_counts"]
                    totals[row["kind"], "exact" if exact else "different"] += 1
                    totals[row["kind"], reason] += 1
                    variants.append({"sample": sample, "allele": allele, "kind": row["kind"],
                                     "exact": exact, "reason": reason, "observed": counts})
    pins.update({str(path): sha(path) for path in (Path(__file__), summary_path)})
    result = {"status": "TECHNICAL_REPLAY_ONLY", "training_labels_attached": 0, "reference": "GRCh38",
              "seed": args.seed, "per_sample_and_kind": args.per_group,
              "replayed": len(variants), "counts": {f"{k}:{r}": v for (k, r), v in sorted(totals.items())},
              "rows": variants, "source_sha256": pins}
    tmp = args.output.with_suffix(".partial")
    with tmp.open("x") as stream:
        json.dump(result, stream, sort_keys=True)
        stream.write("\n")
    tmp.replace(args.output)
    print(result["replayed"], result["counts"], flush=True)


if __name__ == "__main__":
    main()
