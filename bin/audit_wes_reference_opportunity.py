#!/usr/bin/env python3
"""Count exact native REF-only evidence opportunities in frozen WES staging."""

import argparse
from collections import Counter
import json
from pathlib import Path
import platform

import polars as pl
import pysam

from assess_negative_label_evidence import digest, required_zero_alt_depth

KEY = ["chrom", "pos", "ref", "alt"]
LIMITS = (0.005, 0.01, 0.02, 0.05)
CONFIDENCE = 0.95
KINDS = ("SNV", "deletion", "insertion")


def checked(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Checksum mismatch: {path}")
    return path


def read(path):
    return json.loads(path.read_text())


def allele_kind(ref, alt):
    if not ref or not alt or ref == alt or set(ref + alt) - set("ACGT"):
        raise ValueError("Invalid staged allele")
    if len(ref) == len(alt) == 1:
        return "SNV"
    if min(len(ref), len(alt)) != 1 or ref[0] != alt[0]:
        raise ValueError("Unsupported staged allele shape")
    return "deletion" if len(ref) > len(alt) else "insertion"


def role_evidence(role, indel):
    if indel:
        evidence = pl.col(f"{role}_haplotype_evidence").struct
        ref = evidence.field("ref")
        alt = evidence.field("alt")
        other = evidence.field("other")
        ambiguous = evidence.field("ambiguous")
        depth = ref + alt + other + ambiguous
    else:
        ref = pl.col(f"{role}_ref")
        alt = pl.col(f"{role}_alt")
        ambiguous = pl.col(f"{role}_ambiguous")
        depth = pl.col(f"{role}_depth")
        # Ambiguous SNV templates are recorded separately from usable depth.
        other = depth - ref - alt
    valid = pl.all_horizontal(value >= 0 for value in (ref, alt, other, ambiguous))
    status = (
        pl.when(~valid.fill_null(False)).then(pl.lit("missing_or_invalid"))
        .when(alt > 0).then(pl.lit("focal_alt"))
        .when(other > 0).then(pl.lit("other"))
        .when(ambiguous > 0).then(pl.lit("ambiguous"))
        .when(depth == 0).then(pl.lit("zero_depth"))
        .otherwise(pl.lit("ref_only"))
    )
    return [pl.when(status == "ref_only").then(ref).alias(role),
            status.alias(f"{role}_status")]


def paired_evidence(folder, sample, receipt_hash, protected, extra_columns=None):
    receipt = read(checked(folder / f"{sample}.json", receipt_hash))
    path = checked(folder / f"{sample}.vcf.gz", receipt["vcf_sha256"])
    keys = []
    with pysam.VariantFile(str(path), index_filename=str(checked(
        folder / f"{sample}.vcf.gz.tbi", receipt["index_sha256"]
    ))) as vcf:
        for row in vcf:
            alt, = row.alts
            kind = allele_kind(row.ref, alt)
            keys.append((row.chrom, row.pos, row.ref, alt, kind))
    stage = pl.DataFrame(keys, schema=KEY + ["kind"], orient="row")
    if len(stage) != receipt["candidate_count"]:
        raise ValueError(f"Staged candidate count mismatch: {sample}")
    if stage.select(KEY).n_unique() != len(stage):
        raise ValueError(f"Duplicate staged allele: {sample}")
    if protected:
        guarded = pl.DataFrame(sorted(protected), schema=KEY, orient="row")
        stage = stage.join(guarded.with_columns(pl.lit(True).alias("protected")), on=KEY, how="left")
    else:
        stage = stage.with_columns(pl.lit(False).alias("protected"))
    for indel in (False, True):
        shards = receipt["sources_sha256"]
        # Each sample receipt binds one native SNV shard and one indel haplotype shard.
        parquet, = (Path(name) for name in shards if name.endswith(".parquet")
                    and (Path(name).name == "evidence.parquet") == indel)
        evidence = pl.scan_parquet(checked(parquet, shards[str(parquet)]))
        if indel:
            provenance = parquet.with_name("receipt.json")
            state = read(checked(provenance, shards[str(provenance)]))[
                "index_evidence_provisional"
            ]
            if type(state) is not bool:
                raise ValueError(f"Invalid indel index provenance: {sample}")
            provisional = pl.lit(state)
            alleles = [pl.col(f"normalized_{key}").alias(key) for key in KEY]
        else:
            if evidence.collect_schema()["index_evidence_provisional"] != pl.Boolean:
                raise ValueError(f"Invalid SNV index provenance: {sample}")
            provisional = pl.col("index_evidence_provisional")
            alleles = [pl.col(key) for key in KEY]
        relevant = stage.filter(pl.col("kind").is_in(KINDS[1:] if indel else KINDS[:1]))
        paired = relevant.join(evidence.filter(pl.col("sample_id") == sample).select(
            *alleles, *role_evidence("normal", indel), *role_evidence("tumor", indel),
            provisional.alias("provisional"),
            *(extra_columns(indel) if extra_columns is not None else ()),
        ).collect(), on=KEY, how="inner", validate="1:1")
        if len(paired) != len(relevant) or paired["provisional"].null_count():
            raise ValueError(f"Incomplete exact evidence or index provenance: {sample}")
        yield paired


def audit_sample(folder, sample, receipt_hash, protected):
    counts = {}
    for paired in paired_evidence(folder, sample, receipt_hash, protected):
        clean = (~pl.col("protected").fill_null(False)
                 & pl.col("normal").is_not_null() & pl.col("tumor").is_not_null())
        statuses = ("missing_or_invalid", "focal_alt", "other", "ambiguous",
                    "zero_depth", "ref_only")
        depths = {limit: required_zero_alt_depth(limit, CONFIDENCE) for limit in LIMITS}
        counts.update({
            f'{row.pop("kind")}:{"provisional" if row.pop("provisional") else "index_verified"}': row
            for row in paired.group_by("kind", "provisional").agg(
                pl.len().alias("staged"),
                pl.col("protected").fill_null(False).sum().alias("protected"),
                *((pl.col(f"{role}_status") == status).sum().alias(f"{role}_{status}")
                  for role in ("normal", "tumor") for status in statuses),
                clean.sum().alias("paired_ref_only"),
                *((clean & (pl.col("normal") >= depth) & (pl.col("tumor") >= depth))
                  .sum().alias(str(limit))
                  for limit, depth in depths.items()),
            ).to_dicts()
        })
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", type=Path, help="Tensor artifact completion JSON")
    parser.add_argument("candidates", type=Path, help="Frozen candidate input directory")
    parser.add_argument("protected", type=Path, help="Archived Somatic census JSON")
    parser.add_argument("--protected-sha256", required=True,
                        help="Expected exact archive census digest from verified lineage")
    args = parser.parse_args()
    cohort = read(args.cohort)
    manifest_path = checked(args.candidates / "complete.json", cohort["candidate_cohort_sha256"])
    manifest = read(manifest_path)
    protected = read(checked(args.protected, args.protected_sha256))
    by_sample = {}
    totals = {}
    for sample, receipt_hash in sorted(manifest["receipts"].items()):
        guarded = {(chrom, pos + 1, ref, alt)
                   for row in protected["rows"] if row["sample"] == sample
                   for chrom, pos, ref, alt in [row["key"]]}
        counts = audit_sample(args.candidates, sample, receipt_hash, guarded)
        by_sample[sample] = counts
        for cell, values in counts.items():
            totals.setdefault(cell, Counter()).update(values)
    by_kind = Counter()
    for cell, values in totals.items():
        by_kind[cell.split(":")[0]] += values["staged"]
    if (cohort["status"] != "COMPLETE" or len(by_sample) != cohort["samples"]
            or by_kind != cohort["variant_counts"]
            or sum(row["protected"] for row in totals.values()) != protected["count"]):
        raise ValueError("Completion receipt or protected archive totals did not reconcile")
    print(json.dumps({
        "candidate_cohort_sha256": digest(manifest_path),
        "protected_sha256": args.protected_sha256,
        "tensor_completion_sha256": digest(args.cohort),
        "reference": manifest["reference"],
        "environment": {"python": platform.python_version(), "polars": pl.__version__,
                        "pysam": pysam.__version__},
        "confidence_per_role": CONFIDENCE,
        "ideal_depth_each_role": {limit: required_zero_alt_depth(limit, CONFIDENCE)
                                  for limit in LIMITS},
        "samples": len(by_sample),
        "by_kind_and_index_provenance": totals,
        "by_sample": by_sample,
        "supervised_labels": 0,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
