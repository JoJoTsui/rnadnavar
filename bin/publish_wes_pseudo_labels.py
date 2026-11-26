#!/usr/bin/env python3
"""Publish complete provenance-tagged pseudo-labels for frozen WES candidates."""

import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl
import pysam

from audit_wes_reference_opportunity import checked, digest, read

KEY = ["chrom", "pos", "ref", "alt"]
CLASSES = ("Reference", "Germline", "Somatic")
LOGITS = ("logit_reference", "logit_germline", "logit_somatic")
POLICY = "seq2neo_supplement_full_pseudo_v1"
NATIVE = {"GERMLINE": "Germline", "RefCall": "Reference"}


def assign(candidates, teacher):
    if candidates.select(KEY).n_unique() != len(candidates):
        raise ValueError("Duplicate candidate allele")
    candidate_known = (pl.col("weak_target").is_not_null()
                       | pl.col("native_caller_filter").is_in(list(NATIVE)).fill_null(False))
    requested = candidates.filter(~candidate_known).select(KEY)
    if (teacher.select(KEY).n_unique() != len(teacher) or len(requested) != len(teacher)
            or not requested.join(teacher.select(KEY), on=KEY, how="anti").is_empty()
            or not teacher.select(pl.all_horizontal(pl.col(LOGITS).is_finite()).fill_null(False).all()).item()):
        raise ValueError("Teacher scores do not cover the exact unknown population")
    if set(candidates["weak_target"].drop_nulls().unique().to_list()) - set(CLASSES):
        raise ValueError("Invalid retained weak target")
    teacher = teacher.with_columns(
        pl.concat_list(*[pl.col(name) for name in LOGITS]).list.arg_max().replace_strict(
            dict(enumerate(CLASSES)), return_dtype=pl.String).alias("teacher_class"),
        pl.max_horizontal(*LOGITS).alias("max_logit"),
    ).with_columns(
        (1.0 / pl.sum_horizontal(*[(pl.col(name) - pl.col("max_logit")).exp() for name in LOGITS]))
        .alias("teacher_max_softmax")
    ).drop("max_logit")
    return candidates.join(teacher, on=KEY, how="left", validate="1:1").with_columns(
        pl.coalesce(
            "weak_target",
            pl.col("native_caller_filter").replace_strict(NATIVE, default=None, return_dtype=pl.String),
            "teacher_class",
        ).alias("pseudo_target"),
        pl.when(pl.col("weak_target").is_not_null()).then(pl.lit("retained_weak"))
        .when(pl.col("teacher_class").is_not_null()).then(pl.lit("frozen_teacher"))
        .otherwise(pl.lit("native_caller_only")).alias("pseudo_source"),
    )


def write_vcf(path, original, table, *, policy=POLICY):
    with pysam.VariantFile(str(original)) as candidate_vcf:
        header = pysam.VariantHeader()
        for contig, definition in candidate_vcf.header.contigs.items():
            header.contigs.add(contig, length=definition.length)
    for label in CLASSES:
        header.filters.add(label, None, None, "Experimental weak or pseudo-label")
    header.info.add("PSEUDO_SOURCE", 1, "String", "Origin of the experimental target")
    header.info.add("PSEUDO_POLICY", 1, "String", "Versioned experimental target policy")
    order = {contig: rank for rank, contig in enumerate(header.contigs)}
    frame = table.select(*KEY, "pseudo_target", "pseudo_source").sort(
        pl.col("chrom").replace_strict(order), "pos", "ref", "alt")
    with pysam.BGZFile(str(path), "w") as stream:
        stream.write(str(header).encode())
        for part in frame.iter_slices(8192):
            text = "".join(
                f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{target}\t"
                f"PSEUDO_SOURCE={source};PSEUDO_POLICY={policy}\n"
                for chrom, pos, ref, alt, target, source in part.iter_rows()
            )
            stream.write(text.encode())
    pysam.tabix_index(str(path), preset="vcf")
    with pysam.VariantFile(str(path)) as result:
        written = ((r.chrom, r.pos, r.ref, r.alts[0], next(iter(r.filter)),
                    r.info["PSEUDO_SOURCE"], r.info["PSEUDO_POLICY"])
                   for r in result.fetch())
        if any(a != (*b, policy) for a, b in zip(written, frame.iter_rows(), strict=True)):
            raise ValueError("Packed attachment VCF round-trip differs")


def run(args):
    ledger = read(args.ledger)
    cohort = read(checked(args.cohort, ledger["tensor_receipt_sha256"]))
    stage_path = checked(args.candidates / "complete.json", ledger["candidate_manifest_sha256"])
    stage = read(stage_path)
    stage_entries = {entry["sample"]: entry for entry in cohort["stages"]}
    if (cohort["status"] != "COMPLETE" or cohort["candidate_cohort_sha256"] != ledger["candidate_manifest_sha256"]
            or set(ledger["sample_ledgers"]) != set(stage["receipts"])
            or set(ledger["sample_ledgers"]) != set(stage_entries)
            or len(stage_entries) != cohort["samples"]):
        raise ValueError("Candidate rosters or cohort lineage differ")
    sources = []
    files = {}
    counts = Counter()
    by_kind = Counter()
    teacher_inputs = None
    ledger_digest = digest(args.ledger)
    cohort_digest = digest(args.cohort)
    with TemporaryDirectory(prefix=".full-pseudo-", dir=args.output.parent) as scratch:
        root = Path(scratch) / "bundle"
        root.mkdir(mode=0o700)
        for sample, entry in sorted(ledger["sample_ledgers"].items()):
            path = checked(args.ledger.parent / entry["path"], entry["sha256"])
            score_receipt = read(args.teacher / f"{sample}.json")
            if teacher_inputs is None:
                teacher_inputs = score_receipt["inputs"]
            if (score_receipt["sample"] != sample or score_receipt["inputs"] != teacher_inputs
                    or score_receipt["candidate_ledger_sha256"] != entry["sha256"]
                    or teacher_inputs["candidate_ledger"] != ledger_digest
                    or teacher_inputs["cohort"] != cohort_digest
                    or teacher_inputs["checkpoint"] != args.checkpoint_sha256
                    or teacher_inputs["bundle"] != args.bundle_sha256
                    or teacher_inputs["evosomatic_revision"] != args.evosomatic_revision):
                raise ValueError(f"Teacher provenance mismatch: {sample}")
            teacher = pl.read_parquet(checked(args.teacher / f"{sample}.parquet",
                                              score_receipt["table_sha256"]))
            if len(teacher) != score_receipt["rows"]:
                raise ValueError(f"Teacher count mismatch: {sample}")
            candidates = pl.read_parquet(path)
            if candidates["sample_id"].unique().to_list() != [sample]:
                raise ValueError(f"Candidate ledger contains a different sample: {sample}")
            data = assign(candidates, teacher)
            if (len(data) != entry["rows"] or data["pseudo_target"].null_count()
                    or data.filter(pl.col("chrom").is_in(["chr1", "chr21", "chr22"])).height):
                raise ValueError(f"Invalid cohort, unassigned target or held-out chromosome: {sample}")
            counts.update({(source, target): n for source, target, n in
                           data.group_by("pseudo_source", "pseudo_target").len().iter_rows()})
            by_kind.update({(kind, target): n for kind, target, n in
                            data.group_by("kind", "pseudo_target").len().iter_rows()})
            source = read(checked(args.candidates / f"{sample}.json", stage["receipts"][sample]))
            if (source["sample_id"] != sample or source["candidate_count"] != len(data)
                    or stage_entries[sample]["candidate_input_sha256"] != stage["receipts"][sample]
                    or stage_entries[sample]["sites"] != len(data)):
                raise ValueError(f"Tensor stage and pseudo-label receipt differ: {sample}")
            original = checked(args.candidates / f"{sample}.vcf.gz", source["vcf_sha256"])
            with pysam.VariantFile(str(original)) as pinned:
                original_rows = []
                for row in pinned:
                    alt, = row.alts
                    original_rows.append((row.chrom, row.pos, row.ref, alt))
            original_keys = set(original_rows)
            if (len(original_rows) != len(original_keys) or len(original_keys) != len(data)
                    or original_keys != set(data.select(KEY).iter_rows())):
                raise ValueError(f"Pseudo-label keys differ from staged allele keys: {sample}")
            labels = root / f"{sample}.pseudo.vcf.gz"
            write_vcf(labels, original, data)
            sources.append({**source["sample"], "vcf": str(args.output.resolve() / labels.name)})
            table = root / f"{sample}.parquet"
            data.write_parquet(table)
            for output in (labels, Path(str(labels) + ".tbi"), table):
                files[output.name] = digest(output)
            print(sample, len(data), len(teacher), flush=True)
        if (len(sources) != cohort["samples"] or sum(counts.values()) != cohort["total_sites"]
                or sum(n for (source, _), n in counts.items() if source == "retained_weak") != ledger["weak_targets"]
                or sum(n for (source, _), n in counts.items() if source == "frozen_teacher") != sum(
                    n for name, n in ledger["unresolved_by_native_caller_filter"].items() if name not in NATIVE
                )):
            raise ValueError("Full pseudo-label cohort did not reconcile")
        manifest = root / "full-pseudo.samples.json"
        manifest.write_text(json.dumps({"schema_version": 1, "samples": sources}, indent=2) + "\n")
        receipt = {
            "status": "COMPLETE_EXPERIMENTAL_PSEUDO_LABELS",
            "policy": POLICY, "qualified_supervised_labels_added": 0, "experimental_only": True,
            "samples": len(sources), "rows": sum(counts.values()),
            "by_source_and_class": {":".join(key): n for key, n in sorted(counts.items())},
            "by_kind_and_class": {":".join(key): n for key, n in sorted(by_kind.items())},
            "samples_sha256": digest(manifest), "output_sha256": files,
            "input_ledger_sha256": ledger_digest, "teacher_inputs": teacher_inputs,
            "teacher_class_order": CLASSES, "teacher_tie_break": "first class in class order",
            "reference": ledger["reference"], "publish_code_sha256": digest(Path(__file__)),
        }
        (root / "full-pseudo-label-receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        root.rename(args.output)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("ledger", "cohort", "candidates", "teacher", "output"):
        p.add_argument(f"--{name}", type=Path, required=True)
    for name in ("checkpoint-sha256", "bundle-sha256", "evosomatic-revision"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--accept-full-pseudo-labels", required=True, action="store_true")
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    run(args)


if __name__ == "__main__":
    main()
