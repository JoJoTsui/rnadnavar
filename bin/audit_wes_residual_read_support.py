#!/usr/bin/env python3
"""Quantify same-library corroboration opportunities for caller-missing alleles."""

import argparse
from collections import Counter
import json
from pathlib import Path

import polars as pl

from audit_wes_reference_opportunity import KEY, checked, digest, paired_evidence, read


def extras(indel):
    if indel:
        return [
            pl.col("tumor_haplotype_evidence").struct.field("alt").alias("tumor_alt_templates"),
            pl.col("normal_haplotype_evidence").struct.field("alt").alias("normal_alt_templates"),
        ]
    return [pl.col("tumor_concordant_alt_fragments").alias("tumor_alt_templates"),
            pl.col("normal_alt").alias("normal_alt_templates")]


def run(args):
    native = read(args.native)
    ledger = read(checked(args.ledger, native["candidate_ledger_sha256"]))
    stage = read(checked(args.candidates / "complete.json", ledger["candidate_manifest_sha256"]))
    proposal_path = args.review / "summary.json"
    proposals = read(proposal_path)
    if proposals["source_sha256"][str(args.candidates / "complete.json")] != ledger["candidate_manifest_sha256"]:
        raise ValueError("Germline screen and residual stage differ")
    receipts = {row["sample"]: row for row in native["samples_scanned"]}
    if set(receipts) != set(stage["receipts"]):
        raise ValueError("Unexpected residual sample roster")
    output = {}
    total = Counter()
    for sample, target in sorted(receipts.items()):
        frame = pl.read_parquet(checked(args.native.parent / target["path"], target["sha256"]))
        proposal = proposals["sample_receipts"].get(sample)
        per_sample = Counter()
        if proposal:
            data = read(checked(args.review / f"{sample}.json", proposal["sha256"]))
            keys = {tuple(row["allele"]) for row in data["rows"]}
            per_sample["previous_balanced_normal_proposals"] = sum(
                key in keys for key in frame.select(KEY).iter_rows()
            )
        for pair in paired_evidence(args.candidates, sample, stage["receipts"][sample],
                                    set(), extra_columns=extras):
            overlap = pair.join(frame.select(*KEY, "native_status"), on=KEY, how="inner", validate="1:1")
            for row in overlap.group_by("kind", "provisional").agg(
                pl.len().alias("residual"),
                *((pl.min_horizontal("normal", "tumor") >= depth)
                  .and_(pl.col("normal").is_not_null() & pl.col("tumor").is_not_null())
                  .fill_null(False).sum().alias(f"paired_clean_ref_{depth}")
                  for depth in (60, 149, 299)),
                ((pl.col("tumor_alt_templates") >= 3) & (pl.col("normal") >= 29))
                .fill_null(False).sum().alias("tumor_alt3_callable_ref_normal"),
                (pl.col("native_status") == "exact_Somatic").sum().alias("native_pass"),
                ((pl.col("native_status") == "exact_Somatic")
                 & (pl.col("tumor_alt_templates") >= 3) & (pl.col("normal") >= 29))
                .fill_null(False).sum().alias("native_pass_tumor_alt3_callable_ref_normal"),
                ((pl.col("native_status") == "exact_Somatic") & (pl.col("normal_alt_templates") > 0))
                .fill_null(False).sum().alias("native_pass_normal_alt_observed"),
            ).iter_rows(named=True):
                kind = row.pop("kind")
                provenance = "index_provisional" if row.pop("provisional") else "index_verified"
                per_sample.update({f"{kind}:{provenance}:{name}": value for name, value in row.items()})
        if sum(n for k, n in per_sample.items() if k.endswith(":residual")) != len(frame):
            raise ValueError(f"Residual read join incomplete: {sample}")
        output[sample] = per_sample
        total.update(per_sample)
    if sum(n for k, n in total.items() if k.endswith(":residual")) != native["rows"]:
        raise ValueError("Residual full-cohort count mismatch")
    return {"status": "COMPLETE_RESIDUAL_READ_OPPORTUNITY_AUDIT", "new_training_targets": 0,
            "reference": ledger["reference"],
            "input_sha256": {str(p): digest(p) for p in
                             (args.native, args.ledger, proposal_path, Path(__file__))},
            "by_sample": output, "totals": total}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("native", "ledger", "review", "candidates"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    result = run(parser.parse_args())
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
