#!/usr/bin/env python3
"""Replay exact blood-normal genotypes and DNA archive filters for residual WES alleles."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import polars as pl

from audit_wes_reference_opportunity import KEY, checked, digest, read


def replay_genotypes(sample, keys, source, reference, folder):
    receipts = source["sources_sha256"]
    path, = (Path(name) for name in receipts if name.endswith("/receipt.json")
             and "v35-native-bulk-" in name)
    alignments, = (entry["alignments"] for entry in read(checked(path, receipts[str(path)]))["samples"]
                   if entry["canonical_sample"] == sample)
    normal = alignments["normal"]
    if normal["index_status"] != "previously_verified":
        raise ValueError(f"Unverified source normal index: {sample}")
    bam = Path(normal["bam"])
    stat = bam.stat()
    if [stat.st_ino, stat.st_size, stat.st_mtime_ns] != normal["stat"]:
        raise ValueError(f"Normal BAM has changed since the evidence receipt: {sample}")
    index = checked(Path(normal["index"]), normal["index_sha256"])
    anchors = {(chrom, pos) for chrom, pos, _, _ in keys}
    targets = folder / "targets.tsv"
    target_set = sorted(keys)
    targets.write_text("".join(f"{chrom}\t{pos}\t{ref},{alt}\n" for chrom, pos, ref, alt in target_set))
    sites = folder / "genotype-sites.tsv"
    sites.write_text("".join(f"{chrom}\t{pos}\n" for chrom, pos in sorted(anchors)))
    subprocess.run(["bgzip", str(targets)], check=True)
    targets = targets.with_suffix(".tsv.gz")
    subprocess.run(["tabix", "-s1", "-b2", "-e2", str(targets)], check=True)
    raw = folder / "calls.bcf"
    command = ["bcftools", "mpileup", "-R", str(sites), "-q", "20", "-Q", "20", "-a",
               "FORMAT/AD,FORMAT/DP", "-Ou", "-f", reference, f'{normal["bam"]}##idx##{index}']
    with subprocess.Popen(command, stdout=subprocess.PIPE) as pileup:
        call = subprocess.run(["bcftools", "call", "-m", "-C", "alleles", "-T", str(targets),
                               "-a", "GQ", "-Ob", "-o", str(raw)], stdin=pileup.stdout)
        pileup.stdout.close()
        if pileup.wait() or call.returncode:
            raise RuntimeError(f"Constrained genotype failed: {sample}")
    normalized = folder / "normalized.bcf"
    subprocess.run(["bcftools", "norm", "-f", reference, "-c", "e", "-m", "-any", "--multi-overlaps", ".",
                    "-Ob", "-o", str(normalized), str(raw)], check=True)
    text = subprocess.check_output(["bcftools", "query", "-f",
                                    "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT\\t%GQ\\t%DP]\\n",
                                    str(normalized)], text=True)
    genotypes = {}
    for line in text.splitlines():
        chrom, pos, ref, alt, gt, gq, depth = line.split("\t")
        key = chrom, int(pos), ref, alt
        if key in keys:
            if key in genotypes:
                raise ValueError(f"Duplicate exact genotype: {sample}")
            genotypes[key] = gt, None if gq == "." else int(gq), None if depth == "." else int(depth)
    return genotypes, {"normal_index_sha256": normal["index_sha256"], "normal_bam_stat": normal["stat"],
                       "alignment_receipt_sha256": receipts[str(path)],
                       "targets_sha256": digest(targets),
                       "normalized_calls_sha256": digest(normalized)}


def alternate_pass(sample, row, keys, folder):
    source_ds = Path(row["ds_input"])
    sites = folder / "archive-sites.tsv"
    sites.write_text("".join(f"{chrom}\t{pos}\n" for chrom, pos in sorted({key[:2] for key in keys})))
    calls = {}
    shas = {}
    for caller in ("mutect2", "strelka"):
        path = (source_ds.parents[2] / caller / source_ds.parent.name
                / source_ds.name.replace(".deepsomatic.", f".{caller}."))
        shas[caller] = digest(path)
        for line in subprocess.check_output(
            ["bcftools", "query", "-T", str(sites), "-i", 'FILTER="PASS"', "-f",
             "%CHROM\\t%POS\\t%REF\\t%ALT\\n", str(path)], text=True
        ).splitlines():
            chrom, pos, ref, alt = line.split("\t")
            key = chrom, int(pos), ref, alt
            if key in keys:
                calls.setdefault(key, set()).add(caller)
    return calls, shas


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "roster", "review", "identity", "candidates", "ledger", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    manifest = read(args.archive)
    roster = read(checked(args.roster, manifest["roster_sha256"]))
    sources = {row["canonical_alias"]: row for row in roster["samples"]}
    ledger = read(checked(args.ledger, manifest["candidate_ledger_sha256"]))
    stage = read(checked(args.candidates / "complete.json", ledger["candidate_manifest_sha256"]))
    status = read(args.identity / "label-status.json")
    bound = status["inputs_sha256"]
    identity = read(checked(args.identity / "summary.json", bound[str(args.identity / "summary.json")]))
    tissue_path = args.identity / "specimen-metadata.json"
    specimens = read(checked(tissue_path, bound[str(tissue_path)]))
    blood = {row["sample"] for row in specimens["samples"] if row["status"] == "peripheral_blood_lymphocytes"}
    matched = {row["sample"] for row in identity["identity_rows"] if row["screen"] == "pass"}
    if len(blood & matched) != status["samples_with_normal_tissue_metadata_and_pair_match"]:
        raise ValueError("Verified blood-normal roster mismatch")
    review_path = args.review / "summary.json"
    proposals = read(checked(review_path, bound[str(review_path)]))
    if proposals["source_sha256"][str(args.candidates / "complete.json")] != ledger["candidate_manifest_sha256"]:
        raise ValueError("Balanced-normal proposals are from a different stage")

    checked(Path(manifest["reference"]), proposals["reference_sha256"])

    def process(entry, output):
        sample = entry["sample"]
        frame = pl.read_parquet(checked(args.archive.parent / entry["path"], entry["sha256"]))
        keys = set(frame.select(KEY).iter_rows())
        if len(keys) != entry["rows"]:
            raise ValueError(f"Residual allele count mismatch: {sample}")
        balanced = set()
        if sample in proposals["sample_receipts"]:
            receipt = proposals["sample_receipts"][sample]
            data = read(checked(args.review / f"{sample}.json", receipt["sha256"]))
            balanced = {tuple(row["allele"]) for row in data["rows"] if row["sample"] == sample
                        and row["proposed_class"] == "Germline"}
            if len(balanced) != receipt["proposed"]:
                raise ValueError(f"Balanced-normal proposal count mismatch: {sample}")
            balanced &= keys
        with TemporaryDirectory(dir=output) as work:
            folder = Path(work)
            alternate, checksums = alternate_pass(sample, sources[sample], keys, folder)
            genotypes, genotype_inputs = {}, {}
            attempted = set()
            if balanced and sample in blood & matched:
                source = read(checked(args.candidates / f"{sample}.json", stage["receipts"][sample]))
                anchors = {}
                for key in balanced:
                    anchors[key[:2]] = anchors.get(key[:2], 0) + 1
                attempted = {key for key in balanced if anchors[key[:2]] == 1}
                if attempted:
                    genotypes, genotype_inputs = replay_genotypes(sample, attempted, source,
                                                                  manifest["reference"], folder)
        path = output / f"{sample}.json"
        stored_keys = alternate.keys() | balanced
        values = [dict(allele=key, alternate_pass=sorted(alternate.get(key, ())),
                       balanced_normal=key in balanced, attempted=key in attempted,
                       genotype=genotypes.get(key)) for key in sorted(stored_keys)]
        path.write_text(json.dumps({"sample": sample, "verified_blood": sample in blood,
                                    "donor_match": sample in matched, "rows": values}, sort_keys=True))
        print(sample, "targets", len(attempted), "exact", len(genotypes), flush=True)
        return {"sample": sample, "path": path.name, "sha256": digest(path), "rows": len(keys),
                "alternate_sha256": checksums, "genotype_inputs": genotype_inputs,
                "balanced_candidates": len(balanced), "attempted": len(attempted),
                "exact_genotypes": len(genotypes)}

    if args.output.exists():
        raise FileExistsError(args.output)
    with TemporaryDirectory(dir=args.output.parent) as work:
        output = Path(work) / "bundle"
        output.mkdir()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            entries = list(pool.map(lambda row: process(row, output), manifest["samples_scanned"]))
        if sum(row["rows"] for row in entries) != manifest["rows"]:
            raise ValueError("Residual replay row count mismatch")
        report = {"rows": manifest["rows"], "samples": entries, "archive_sha256": digest(args.archive),
                  "identity_sha256": digest(args.identity / "label-status.json"),
                  "review_sha256": digest(review_path), "reference_sha256": proposals["reference_sha256"],
                  "code_sha256": digest(Path(__file__)), "bcftools": subprocess.check_output(
                      ["bcftools", "--version"], text=True).splitlines()[0]}
        (output / "replay.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        output.rename(args.output)


if __name__ == "__main__":
    main()
