#!/usr/bin/env python3
"""Measure exact SEQC2 alleles across short and long paired-specimen DNA assays."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path

import pysam

from assess_negative_label_evidence import digest, required_zero_alt_depth
from audit_seqc2_wes_class_controls import select_controls
from audit_wes_germline_review import observations
from audit_wes_reference_opportunity import allele_kind

SEED = "seqc2-wgs-hifi-route-challenge-v1"
DEPTH = {limit: required_zero_alt_depth(limit, 0.95) for limit in (0.1, 0.05)}
IDENTITIES = {
    "illumina": ("ILLUMINA", ("WGS_IL_N_1", "WGS_IL_T_1")),
    "hifi": ("PACBIO", ("HCC1395-BL", "HCC1395")),
}


def priority(allele):
    return hashlib.sha256(repr((SEED, allele)).encode()).digest()


def clean_ref(record, minimum):
    return record["depth"] == record["ref"] >= minimum and record["alt"] == 0


def observed_state(record, depth):
    if record["depth"] == 0:
        return "unobserved"
    if record["alt"] > 0:
        return "alt"
    if record["ref"] != record["depth"]:
        return "other_or_ambiguous"
    return "ref_callable" if clean_ref(record, depth) else "ref_shallow"


def compare(records):
    metrics = Counter(observations=1)
    for name, (normal, tumor) in records.items():
        metrics[f"{name}_tumor_alt"] += tumor["alt"] > 0
        metrics[f"{name}_normal_alt"] += normal["alt"] > 0
        metrics[f"{name}_paired_observable"] += normal["depth"] > 0 and tumor["depth"] > 0
    metrics["normal_ge3_alt_both"] = all(n["alt"] >= 3 for n, _ in records.values())
    metrics["tumor_alt_both"] = all(t["alt"] > 0 for _, t in records.values())
    metrics["all_roles_observable"] = all(row["depth"] > 0 for pair in records.values() for row in pair)
    for limit, depth in DEPTH.items():
        metrics[f"paired_ref_both_{limit:.2f}"] = all(
            clean_ref(n, depth) and clean_ref(t, depth) for n, t in records.values()
        )
        metrics[f"tumor_alt_and_callable_normal_both_{limit:.2f}"] = all(
            clean_ref(n, depth) and t["alt"] > 0 for n, t in records.values()
        )
        for i, role in enumerate(("normal", "tumor")):
            short, long = (observed_state(records[assay][i], depth) for assay in ("illumina", "hifi"))
            metrics[f"{role}:{limit:.2f}:illumina_{short}:hifi_{long}"] += 1
    return metrics


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if not 0 <= start < end:
            raise ValueError("Invalid exome interval")
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged

def nomination_panel(args, fasta):
    intervals = []
    for line in args.exome.read_text().splitlines():
        if line and not line.startswith("#"):
            chrom, start, end, *_ = line.split("\t")
            if chrom == "chr1":
                intervals.append((int(start), int(end)))
    intervals = merge_intervals(intervals)
    if not intervals:
        raise ValueError("Missing chr1 exome territory")
    starts = [start for start, _ in intervals]

    def in_exome(key):
        chrom, pos, ref, _ = key
        i = bisect_right(starts, pos - 1) - 1
        return chrom == "chr1" and i >= 0 and pos - 1 + len(ref) <= intervals[i][1]

    panel = defaultdict(list)
    # Primary truth positives and distinct WGS-based normal allele nominations.
    for (kind, _), keys in select_controls(args.truth, contains=in_exome).items():
        panel["published_somatic_positive", kind].extend(keys)
    with pysam.VariantFile(args.discovery) as vcf:
        if list(vcf.header.samples) != ["WGS_IL_N_1"]:
            raise ValueError("Wrong SEQC2 discovery normal")
        for row in vcf:
            genotype = row.samples["WGS_IL_N_1"].get("GT") or ()
            if (len(row.alts or ()) != 1 or row.qual is None or row.qual < 30
                    or 1 not in genotype or set(row.filter) - {"PASS"}):
                continue
            alt, = row.alts
            key = row.chrom, row.pos, row.ref, alt
            if not in_exome(key):
                continue
            try:
                kind = allele_kind(row.ref, alt)
            except ValueError:
                continue
            panel["wgs_normal_nomination", kind].append(key)
    for start, end in intervals:
        if end - start < 24:
            continue
        pos = (start + end) // 2 + 1
        ref = fasta.fetch("chr1", pos - 1, pos + 2).upper()
        if len(ref) != 3 or set(ref) - set("ACGT"):
            continue
        base = ref[0]
        alt = next(b for b in "ACGT" if b not in ref[:2])
        options = [("SNV", (base, alt)), ("insertion", (base, base + alt))]
        if ref[1] not in (ref[0], ref[2]):
            options.append(("deletion", (ref[:2], base)))
        for kind, allele in options:
            panel["reference_challenge", kind].append(("chr1", pos, *allele))
    return {key: sorted(set(items), key=priority)[:24] for key, items in sorted(panel.items())}


def run(args):
    with ExitStack() as stack:
        fasta = stack.enter_context(pysam.FastaFile(str(args.reference)))
        panel = nomination_panel(args, fasta)
        counts = defaultdict(Counter)
        provenance = {}
        assays = {}
        identities = set()
        for assay, paths in (("illumina", args.illumina), ("hifi", args.hifi)):
            handles = []
            platform, samples = IDENTITIES[assay]
            for path, sample in zip(paths, samples, strict=True):
                index = Path(f"{path}.bai")
                if not index.exists():
                    index = path.with_suffix(".bai")
                handle = stack.enter_context(pysam.AlignmentFile(str(path), "rb",
                    index_filename=str(index), require_index=True))
                stat = path.stat()
                identity = stat.st_dev, stat.st_ino
                groups = handle.header.to_dict().get("RG", [])
                if (identity in identities or not groups
                        or {(g.get("PL"), g.get("SM")) for g in groups} != {(platform, sample)}
                        or handle.get_reference_length("chr1") != fasta.get_reference_length("chr1")):
                    raise ValueError(f"Unexpected SEQC2 platform, specimen role or reference: {path}")
                identities.add(identity)
                provenance[str(path)] = {"size_bytes": stat.st_size,
                    "index_sha256": digest(index),
                    "header_sha256": hashlib.sha256(str(handle.header).encode()).hexdigest()}
                handles.append(handle)
            assays[assay] = handles
        for (pool, kind), alleles in panel.items():
            for allele in sorted(alleles):
                observed = {assay: [observations(bam, allele, fasta, paired=assay == "illumina")
                                    for bam in handles] for assay, handles in assays.items()}
                counts[f"{pool}:{kind}"].update(compare(observed))
    if not counts or sum(r["observations"] for r in counts.values()) != sum(map(len, panel.values())):
        raise ValueError("Incomplete orthogonal control observations")
    return {"analysis": "observation_challenge_only", "supervised_labels": 0,
            "normal_nomination_conditioning": "Illumina WGS discovery; HiFi corroboration",
            "indel_scope": "exact expected sequence with 8-base flanks, exploratory for repeats",
            "reference": "GRCh38", "pysam": pysam.__version__,
            "panel_hash": hashlib.sha256(repr(panel).encode()).hexdigest(),
            "ideal_zero_alt_depth_per_role": DEPTH, "by_pool_and_kind": counts,
            "sources_sha256": {str(path): digest(path) for path in (
                args.exome, args.discovery, Path(f"{args.reference}.fai"), *args.truth)},
            "bam_provenance": provenance, "bam_content_rehashed": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "exome", "discovery"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--truth", type=Path, nargs=2, required=True)
    for name in ("illumina", "hifi"):
        parser.add_argument(f"--{name}", type=Path, nargs=2, metavar=("NORMAL", "TUMOR"), required=True)
    print(json.dumps(run(parser.parse_args()), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
