#!/usr/bin/env python3
"""Reconcile residual weak labels and publish a teacher-free attachment manifest."""

import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl
import pysam

from audit_wes_reference_opportunity import KEY, checked, digest, read
from publish_wes_pseudo_labels import NATIVE, write_vcf
from wes_residual_label_policy import decide

POLICY = "seq2neo_supplement_residual_evidence_v1"


def assign(alleles, evidence):
    evidence_rows = {tuple(row["allele"]): row for row in evidence["rows"]}
    if len(evidence_rows) != len(evidence["rows"]):
        raise ValueError("Duplicated exact evidence key")
    result = []
    for *key, native, filters in alleles.select(*KEY, "native_status", "original_native_filters").iter_rows():
        row = evidence_rows.pop(tuple(key), {})
        balanced = row.get("balanced_normal", False)
        callers = row.get("alternate_pass", [])
        archive_pass = "PASS" in filters or bool(callers)
        genotype, gq, depth = row.get("genotype") or (None, None, None)
        target, reason = decide(verified_blood=evidence["verified_blood"],
                                donor_match=evidence["donor_match"], balanced_normal=balanced,
                                genotype=genotype, gq=gq, depth=depth, archived_somatic=archive_pass)
        if native == "conflicting_exact_filters" and not archive_pass:
            target, reason = None, "conflicting_exact_archive_filters"
        elif target is None and archive_pass and not balanced:
            reason = "archive_pass_needs_tumor_normal_adjudication"
        elif target is None and not archive_pass and not balanced:
            reason = "no_qualified_class_evidence"
        result.append((target, reason, callers, balanced, row.get("attempted", False),
                       genotype, gq, depth))
    if evidence_rows:
        raise ValueError("Exact evidence is outside the residual set")
    return alleles.hstack(pl.DataFrame(result, schema={
        "replacement_target": pl.String, "resolution_reason": pl.String,
        "alternate_pass": pl.List(pl.String), "balanced_normal": pl.Boolean,
        "genotype_attempted": pl.Boolean, "normal_gt": pl.String, "normal_gq": pl.Int64,
        "normal_dp": pl.Int64,
    }, orient="row"))


def run(args):
    archive = read(args.archive)
    replay = read(args.replay)
    checked(args.archive, replay["archive_sha256"])
    ledger = read(checked(args.ledger, archive["candidate_ledger_sha256"]))
    cohort = read(checked(args.cohort, ledger["tensor_receipt_sha256"]))
    stage = read(checked(args.candidates / "complete.json", ledger["candidate_manifest_sha256"]))
    entries = {row["sample"]: row for row in archive["samples_scanned"]}
    receipts = {row["sample"]: row for row in replay["samples"]}
    tensors = {row["sample"]: row for row in cohort["stages"]}
    if (cohort["status"] != "COMPLETE" or cohort["candidate_cohort_sha256"] != ledger["candidate_manifest_sha256"]
            or not set(entries) == set(receipts) == set(ledger["sample_ledgers"]) == set(stage["receipts"]) == set(tensors)
            or len(entries) != len(replay["samples"]) or len(entries) != cohort["samples"]):
        raise ValueError("Residual, evidence and tensor rosters differ")
    counts = Counter()
    kinds = Counter()
    resolution = Counter()
    by_kind_reason = Counter()
    files, samples, per_sample = {}, [], {}
    with TemporaryDirectory(prefix=".residual-labels-", dir=args.output.parent) as work:
        root = Path(work) / "bundle"
        root.mkdir(mode=0o700)
        for sample, entry in sorted(entries.items()):
            residual = pl.read_parquet(checked(args.archive.parent / entry["path"], entry["sha256"]))
            receipt = receipts[sample]
            evidence = read(checked(args.replay.parent / receipt["path"], receipt["sha256"]))
            if (len(residual) != entry["rows"] or len(residual) != receipt["rows"]
                    or evidence["sample"] != sample or residual.select(KEY).n_unique() != len(residual)
                    or residual["sample_id"].unique().to_list() != [sample]):
                raise ValueError(f"Unreconciled evidence: {sample}")
            resolved = assign(residual, evidence)
            per_sample[sample] = {"rows": len(resolved), "by_reason": dict(resolved["resolution_reason"].value_counts().iter_rows())}
            resolution.update(per_sample[sample]["by_reason"])
            by_kind_reason.update({
                (kind, reason): n for kind, reason, n in resolved.group_by(
                    "kind", "resolution_reason").len().iter_rows()})
            path = root / f"{sample}.residual.parquet"
            resolved.write_parquet(path)
            files[path.name] = digest(path)
            source = ledger["sample_ledgers"][sample]
            original = pl.read_parquet(checked(args.ledger.parent / source["path"], source["sha256"]))
            if (len(original) != source["rows"] or original.select(KEY).n_unique() != len(original)
                    or original["sample_id"].unique().to_list() != [sample]
                    or original.filter(pl.col("chrom").is_in(["chr1", "chr21", "chr22"])).height):
                raise ValueError(f"Original staged candidate keys are invalid: {sample}")
            accepted_target = pl.coalesce("weak_target", pl.col("native_caller_filter").replace_strict(
                NATIVE, default=None, return_dtype=pl.String))
            original = original.with_columns(accepted_target.alias("accepted_target"))
            if set(original.filter(pl.col("accepted_target").is_null()).select(KEY).iter_rows()) != set(
                    resolved.select(KEY).iter_rows()):
                raise ValueError(f"Residual and accepted labels do not partition the exact tensor keys: {sample}")
            labels = original.join(resolved.select(*KEY, "replacement_target"), on=KEY, how="left", validate="1:1")
            labels = labels.with_columns(
                pl.coalesce("accepted_target", "replacement_target").alias("pseudo_target"),
                pl.when(pl.col("weak_target").is_not_null()).then(pl.lit("retained_weak"))
                .when(pl.col("accepted_target").is_not_null()).then(pl.lit("native_caller_only"))
                .otherwise(pl.lit("blood_normal_genotype_weak")).alias("pseudo_source"),
            ).filter(pl.col("pseudo_target").is_not_null())
            if set(labels["pseudo_target"].unique()) - {"Germline", "Reference", "Somatic"}:
                raise ValueError(f"Unexpected training target in {sample}")
            counts.update({(source, target): n for source, target, n in labels.group_by(
                "pseudo_source", "pseudo_target").len().iter_rows()})
            kinds.update({(kind, target): n for kind, target, n in resolved.drop_nulls("replacement_target").group_by(
                "kind", "replacement_target").len().iter_rows()})
            candidate = read(checked(args.candidates / f"{sample}.json", stage["receipts"][sample]))
            if (candidate["sample_id"] != sample or candidate["candidate_count"] != len(original)
                    or tensors[sample]["candidate_input_sha256"] != stage["receipts"][sample]
                    or tensors[sample]["sites"] != len(original)):
                raise ValueError(f"Candidate and feature provenance differ: {sample}")
            staged_vcf = checked(args.candidates / f"{sample}.vcf.gz", candidate["vcf_sha256"])
            with pysam.VariantFile(str(staged_vcf)) as stream:
                staged = [(row.chrom, row.pos, row.ref, row.alts[0]) for row in stream]
            if len(staged) != len(original) or set(staged) != set(original.select(KEY).iter_rows()):
                raise ValueError(f"Exact staged VCF keys differ from the ledger: {sample}")
            vcf = root / f"{sample}.labels.vcf.gz"
            write_vcf(vcf, staged_vcf, labels, policy=POLICY)
            samples.append({**candidate["sample"], "vcf": str(args.output.resolve() / vcf.name)})
            for output in (vcf, Path(str(vcf) + ".tbi")):
                files[output.name] = digest(output)
        accepted = sum(n for (source, _), n in counts.items() if source != "blood_normal_genotype_weak")
        retained = sum(n for (source, _), n in counts.items() if source == "retained_weak")
        added = sum(kinds.values())
        total = archive["rows"]
        if (accepted + total != cohort["total_sites"] or accepted != ledger["rows"] - total
                or retained != ledger["weak_targets"] or sum(resolution.values()) != total
                or total != replay["rows"] or sum(counts.values()) != accepted + added):
            raise ValueError("Unreconciled release totals")
        manifest = root / "replacement.samples.json"
        manifest.write_text(json.dumps({"schema_version": 1, "samples": samples}, indent=2) + "\n")
        files[manifest.name] = digest(manifest)
        summary = {"status": "COMPLETE_RESIDUAL_ADJUDICATION", "policy": POLICY, "residual_rows": total,
                   "accepted_labels_preserved": accepted, "new_weak_targets": added,
                   "residual_without_target": total - added,
                   "by_source_and_class": {":".join(key): n for key, n in sorted(counts.items())},
                   "new_by_kind_and_class": {":".join(key): n for key, n in sorted(kinds.items())},
                   "resolutions": resolution, "by_kind_and_reason": {
                       ":".join(key): n for key, n in sorted(by_kind_reason.items())},
                   "by_sample": per_sample, "output_sha256": files,
                   "replay_sha256": digest(args.replay), "archive_sha256": digest(args.archive),
                   "tensor_receipt_sha256": ledger["tensor_receipt_sha256"],
                   "candidate_ledger_sha256": digest(args.ledger), "reference": ledger["reference"],
                   "policy_sha256": digest(Path(__file__).with_name("wes_residual_label_policy.py")),
                   "publisher_sha256": digest(Path(__file__))}
        (root / "replacement-receipt.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
        root.rename(args.output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "replay", "ledger", "candidates", "cohort", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    run(args)


if __name__ == "__main__":
    main()
