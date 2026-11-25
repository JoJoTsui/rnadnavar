#!/usr/bin/env python3
"""Count exact normalized WES supplement nominations from canonical fit samples."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from io import TextIOWrapper
from hashlib import file_digest
from heapq import merge
from itertools import groupby
import json
from pathlib import Path
import subprocess
import sys

from export_wes_source_safe_supplement import FIT, bind_groups, load_json
from package_wes_weak_reference import atomic_json


CONTIGS = {name: i for i, name in enumerate(
    [f"chr{n}" for n in range(1, 23)] + ["chrX", "chrY"]
)}
BASES = frozenset("ACGT")
APPROVED = {"Somatic", "Germline", "Reference"}
WORKFLOW = APPROVED | {"NoConsensus"}
CALLER = {"RefCall", "GERMLINE"}


def sha(path):
    with Path(path).open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def prepare(roster, links, sources):
    aliases, groups = bind_groups(roster, links)
    by_alias = {source["sample_id"]: source for source in sources["sources"]}
    tasks = []
    for group in sorted(set(groups.values())):
        if aliases[group[0]]["pilot_role"] != FIT:
            continue
        options = []
        for alias in group:
            source = by_alias[alias]
            available = all(Path(source[key]).is_file() for key in ("candidate_vcf", "ds_input"))
            alignments = [(Path(aliases[alias][f"{role}_bam"]), Path(aliases[alias][f"{role}_index"]))
                          for role in ("tumor", "normal")]
            ready = all(bam.is_file() and index.is_file() for bam, index in alignments)
            if available and ready:
                stale = sum(index.stat().st_mtime_ns < bam.stat().st_mtime_ns for bam, index in alignments)
                options.append((stale, alias))
        if not options:
            raise ValueError(f"no available canonical sample for {group}")
        _, alias = min(options)
        source = by_alias[alias]
        if source["candidate_vcf_sha256"] != aliases[alias]["workflow_vcf_sha256"]:
            raise ValueError(f"workflow release receipt conflict for {alias}")
        tasks.append({"canonical_alias": alias, "source_group": group,
                      "candidate_vcf": source["candidate_vcf"], "ds_input": source["ds_input"],
                      "vcf_hashes": [source["candidate_vcf_sha256"], source["ds_sha256"]],
                      "older_bam_indexes": min(options)[0]})
    return tasks


def query(path, caller, bcftools):
    filters = CALLER if caller else WORKFLOW
    expression = " || ".join(f'FILTER="{value}"' for value in sorted(filters))
    columns = "%CHROM\t%POS\t%REF\t%ALT\t%FILTER"
    columns += "[\t%DP\t%AD]" if caller else ""
    with subprocess.Popen([bcftools, "query", "-t", ",".join(CONTIGS), "-i", expression,
                           "-f", columns + "\n", str(path)], stdout=subprocess.PIPE, text=True) as proc:
        previous = (-1, 0)
        try:
            for line in proc.stdout:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != (7 if caller else 5):
                    raise ValueError(f"unexpected sample columns: {path}")
                chrom, pos, ref, alts, category = fields[:5]
                locus = CONTIGS[chrom], int(pos)
                if locus < previous or category not in filters:
                    raise ValueError(f"unsorted or unexpected source query: {path}")
                previous = locus
                depth, support = (fields[5], fields[6].split(",")[1:]) if caller else (".", [])
                for index, alt in enumerate(alts.split(",")):
                    yield locus, (ref, alt), caller, category, depth, support[index] if index < len(support) else "."
            if proc.wait():
                raise RuntimeError(f"bcftools query failed: {path}")
        finally:
            if proc.poll() is None:
                proc.terminate()


def joined(workflow, caller):
    """Join alleles at one sorted locus at a time, regardless of ALT ordering."""
    def locus(row):
        return row[0]

    for position, rows in groupby(merge(workflow, caller, key=locus), key=locus):
        by_allele = defaultdict(list)
        for _, allele, *evidence in rows:
            by_allele[allele].append(evidence)
        for allele, observations in sorted(by_allele.items()):
            yield position, allele, observations


def kind(ref, alt):
    if ref == alt or not (ref and alt and set(ref) <= BASES and set(alt) <= BASES):
        return "unresolved_representation"
    if len(ref) == len(alt):
        return "SNV" if len(ref) == 1 else "substitution"
    if min(len(ref), len(alt)) > 1:
        return "complex_length_change"
    return "insertion" if len(ref) == 1 else "deletion"


def stat_key(path):
    stat = Path(path).stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns


def scan(task, directory, bcftools):
    alias = task["canonical_alias"]
    paths = [task["candidate_vcf"], task["ds_input"]]
    before = [stat_key(path) for path in paths]
    if [sha(path) for path in paths] != task["vcf_hashes"]:
        raise ValueError(f"input checksum mismatch: {alias}")
    temp = directory / f"{alias}.partial"
    target = directory / f"{alias}.tsv.gz"
    count, patterns, observed = Counter(), Counter(), Counter()
    names = tuple(CONTIGS)
    with (temp.open("wb") as raw,
          gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=1, mtime=0) as compressed,
          TextIOWrapper(compressed, newline="") as handle):
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "pos", "ref", "alt", "kind", "workflow", "caller", "caller_filter_dp_ad"))
        for (rank, pos), (ref, alt), observations in joined(query(paths[0], False, bcftools), query(paths[1], True, bcftools)):
            workflow = {category for caller, category, _, _ in observations if not caller}
            caller = {category for called, category, _, _ in observations if called}
            evidence = sorted({(category, dp, ad) for called, category, dp, ad in observations if called})
            if not caller and "NoConsensus" not in workflow:
                continue
            variant = kind(ref, alt)
            if variant == "unresolved_representation":
                observed[variant] += 1
                continue
            keys = sorted(caller | ({"NoConsensus"} if "NoConsensus" in workflow else set()))
            signature = "+".join(keys)
            count[variant, signature] += 1
            approved = bool(workflow & APPROVED)
            if approved:
                observed["approved_workflow_collision"] += 1
            alt_count = {int(ad) for _, _, ad in evidence if ad.isdecimal()}
            support = "caller_ALT_unavailable"
            if evidence and len(alt_count) == 1 and all(ad.isdecimal() for _, _, ad in evidence):
                number, = alt_count
                support = "ALT_lt2" if number < 2 else "ALT_gt2" if number > 2 else "ALT2_needs_fragment_review"
            patterns[variant, support, "approved_collision" if approved else "unqualified"] += 1
            writer.writerow((names[rank], pos, ref, alt, variant, "+".join(sorted(workflow)),
                             "+".join(sorted(caller)), ",".join(f"{category}:{dp}:{ad}" for category, dp, ad in evidence)))
    if before != [stat_key(path) for path in paths]:
        raise ValueError(f"source files changed during scan: {alias}")
    temp.replace(target)
    receipt = {"sample": task, "catalog": target.name, "catalog_sha256": sha(target),
               "rows": sum(count.values()), "by_source": {"|".join(k): v for k, v in sorted(count.items())},
               "by_caller_support": {"|".join(k): v for k, v in sorted(patterns.items())},
               "other": dict(observed), "new_training_labels": 0}
    atomic_json(directory / f"{alias}.json", receipt)
    print(f"{alias}: {receipt['rows']:,}", flush=True)
    return receipt


def main():
    parser = ArgumentParser(description=__doc__)
    for field in ("roster", "linkage", "sources", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--linkage-sha256", required=True)
    parser.add_argument("--sources-sha256", required=True)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    paths = {}
    linkage = load_json(args.linkage, paths, args.linkage_sha256)
    roster = load_json(args.roster, paths, linkage["source_sha256"][str(args.roster)])
    sources = load_json(args.sources, paths, args.sources_sha256)
    if sources["reference"] != "GRCh38":
        raise ValueError("expected GRCh38 workflow source")
    tasks = prepare(roster, linkage, sources)
    args.output.mkdir()
    atomic_json(args.output / "roster.json", {"samples": tasks, "source_sha256": paths,
                                             "reference": sources["reference"], "contigs": list(CONTIGS),
                                             "python": sys.version.split()[0], "bcftools":
                                             subprocess.check_output([args.bcftools, "--version"], text=True).splitlines()[0]})
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        futures = [workers.submit(scan, task, args.output, args.bcftools) for task in tasks]
        receipts = [f.result() for f in futures]
    source, support = Counter(), Counter()
    for row in receipts:
        source.update(row["by_source"])
        support.update(row["by_caller_support"])
    atomic_json(args.output / "summary.json", {
        "canonical_fit_samples": len(tasks), "rows": sum(row["rows"] for row in receipts),
        "by_source": dict(source), "by_caller_support": dict(support),
        "sample_receipts": receipts, "roster_sha256": sha(args.output / "roster.json"), "new_training_labels": 0,
    })


if __name__ == "__main__":
    main()
