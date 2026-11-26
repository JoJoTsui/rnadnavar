#!/usr/bin/env python3
"""Build opt-in workflow-derived WES weak labels for frozen novel tensors."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import polars as pl
import pysam

from audit_wes_reference_opportunity import KEY, checked, digest, paired_evidence, read

POLICY = "seq2neo_supplement_workflow_weak_v1"
LABELS = ("Reference", "Germline", "Somatic")
REF_DEPTH = 149
STRINGENT_REF_DEPTH = 299


def native_refcall(value):
    match = re.fullmatch(r"RefCall:([0-9]+):([0-9]+)", value or "")
    if match is None:
        return False
    depth, alt = map(int, match.groups())
    return depth >= 20 and alt <= 2 and 20 * alt <= depth


def decide(*, protected, provisional, workflow, caller, native_counts,
           normal_ref, tumor_ref, germline):
    if protected:
        return "Somatic", "archived_somatic"
    if provisional:
        return None, "index_provisional"
    if workflow != "NoConsensus":
        return None, "unexpected_archived_status"
    if germline and caller == "GERMLINE":
        return "Germline", "native_germline_with_balanced_normal"
    if germline or caller == "GERMLINE":
        return None, "conflicting_or_unqualified_germline_evidence"
    if caller == "RefCall" and not native_refcall(native_counts):
        return None, "native_refcall_conflict_or_missing_counts"
    if caller in (None, "RefCall") and normal_ref is not None and tumor_ref is not None:
        depth = min(normal_ref, tumor_ref)
        if depth >= REF_DEPTH:
            route = ("paired_clean_ref_299" if depth >= STRINGENT_REF_DEPTH
                     else "paired_clean_ref_149")
            return "Reference", route
    return None, "weak_evidence_insufficient"


def write_vcf(path, staged_path, rows):
    with pysam.VariantFile(str(staged_path)) as staged:
        header = pysam.VariantHeader()
        for contig, definition in staged.header.contigs.items():
            header.contigs.add(contig, length=definition.length)
    for label in LABELS:
        header.filters.add(label, None, None, "Workflow-derived weak training target")
    header.info.add("WEAK_LABEL_POLICY", 1, "String", "Version of the weak supervision policy")
    header.info.add("WEAK_LABEL_ROUTE", 1, "String", "Evidence route producing the weak target")
    order = {contig: rank for rank, contig in enumerate(header.contigs)}
    with pysam.VariantFile(str(path), "wz", header=header) as writer:
        for allele, label, route in sorted(rows, key=lambda row: (order[row[0][0]], *row[0][1:])):
            chrom, pos, ref, alt = allele
            record = writer.new_record(contig=chrom, start=pos - 1, alleles=(ref, alt),
                                       filter=label)
            record.info["WEAK_LABEL_POLICY"] = POLICY
            record.info["WEAK_LABEL_ROUTE"] = route
            writer.write(record)
    pysam.tabix_index(str(path), preset="vcf")
    with pysam.VariantFile(str(path)) as reader:
        roundtrip = {((row.chrom, row.pos, row.ref, row.alts[0]), next(iter(row.filter)),
                      row.info["WEAK_LABEL_ROUTE"]) for row in reader.fetch()}
    if len(rows) != len(roundtrip) or roundtrip != set(rows):
        raise ValueError("Weak VCF roundtrip differs from selected keys and classes")


def collect(args, temporary):
    cohort = read(args.cohort)
    path = checked(args.candidates / "complete.json", cohort["candidate_cohort_sha256"])
    stage = read(path)
    review_path = args.review / "summary.json"
    review = read(review_path)
    for file in (args.cohort, path, args.protected):
        checked(file, review["source_sha256"][str(file)])
    if cohort["status"] != "COMPLETE" or cohort["supervised_labels"] != 0:
        raise ValueError("Expected completed unlabeled tensor cohort")
    stage_entries = {row["sample"]: row for row in cohort["stages"]}
    if set(stage_entries) != set(stage["receipts"]) or len(stage_entries) != cohort["samples"]:
        raise ValueError("Tensor completion and candidate rosters differ")
    identity_path = args.identity / "label-status.json"
    identity = read(identity_path)
    samples = {}
    for name in ("summary.json", "specimen-metadata.json"):
        file = args.identity / name
        samples[name] = read(checked(file, identity["inputs_sha256"][str(file)]))
    checked(review_path, identity["inputs_sha256"][str(review_path)])
    passing = {r["sample"] for r in samples["summary.json"]["identity_rows"] if r["screen"] == "pass"}
    blood = {r["sample"] for r in samples["specimen-metadata.json"]["samples"]
             if r["status"] == "peripheral_blood_lymphocytes"}
    blood &= passing
    if len(blood) != identity["samples_with_normal_tissue_metadata_and_pair_match"]:
        raise ValueError("Matched-blood roster does not reconcile")
    protected_doc = read(checked(args.protected, args.protected_sha256))
    protected = defaultdict(set)
    for row in protected_doc["rows"]:
        chrom, pos, ref, alt = row["key"]
        if row["class"] != ["Somatic"]:
            raise ValueError("Unexpected archived protected class")
        protected[row["sample"]].add((chrom, pos + 1, ref, alt))
    if sum(map(len, protected.values())) != protected_doc["count"]:
        raise ValueError("Duplicate protected archive alleles")
    label_manifest = []
    totals = Counter()
    flow = {}
    all_classes = Counter()
    files = {}
    for sample, checksum in sorted(stage["receipts"].items()):
        source = read(checked(args.candidates / f"{sample}.json", checksum))
        if (checksum != stage_entries[sample]["candidate_input_sha256"]
                or source["candidate_count"] != stage_entries[sample]["sites"]):
            raise ValueError(f"Tensor does not bind the exact candidate VCF: {sample}")
        tensor_path = Path(stage_entries[sample]["stage"]) / "unlabeled_stage.json"
        tensor = read(checked(tensor_path, stage_entries[sample]["stage_manifest_sha256"]))
        recipe = tensor["recipe"]
        if (tensor["status"] != "COMPLETE" or tensor["sites"] != source["candidate_count"]
                or recipe["sample_id"] != sample or recipe["inputs"]["vcf"]["sha256"] != source["vcf_sha256"]
                or recipe["inputs"]["fasta"]["sha256"] != review["reference_sha256"]):
            raise ValueError(f"Tensor stage provenance mismatch: {sample}")
        proposed = {}
        if sample in blood:
            proposal = review["sample_receipts"][sample]
            receipt = read(checked(args.review / f"{sample}.json", proposal["sha256"]))
            proposed = {tuple(r["allele"]): r["kind"] for r in receipt["rows"]
                        if r["sample"] == sample and r["proposed_class"] == "Germline"}
            if len(proposed) != proposal["proposed"] or proposed.keys() & protected[sample]:
                raise ValueError(f"Invalid germline proposal set: {sample}")
        rows = []
        seen_proposals = set()
        stats = Counter()
        for frame in paired_evidence(args.candidates, sample, checksum, protected[sample],
                                     extra_columns=lambda _: [pl.col(name) for name in (
                                         "workflow", "caller", "caller_filter_dp_ad"
                                     )]):
            for values in frame.select(*KEY, "kind", "protected", "provisional", "workflow",
                                       "caller", "caller_filter_dp_ad", "normal", "tumor").iter_rows():
                allele = values[:4]
                kind, archived, provisional, workflow, caller, native, normal, tumor = values[4:]
                if allele in proposed:
                    if kind != proposed[allele] or provisional:
                        raise ValueError(f"Germline proposal kind or index differs: {sample}")
                    seen_proposals.add(allele)
                label, route = decide(protected=archived, provisional=provisional, workflow=workflow,
                                      caller=caller, native_counts=native, normal_ref=normal,
                                      tumor_ref=tumor, germline=allele in proposed)
                stats[f"{kind}:{label or 'masked'}:{route}"] += 1
                if label:
                    rows.append((allele, label, route))
                    all_classes[label] += 1
        if sum(stats.values()) != source["candidate_count"] or seen_proposals != proposed.keys():
            raise ValueError(f"Sample accounting mismatch: {sample}")
        totals.update(stats)
        flow[sample] = dict(stats)
        if rows:
            name = f"{sample}.weak.vcf.gz"
            write_vcf(temporary / name, args.candidates / f"{sample}.vcf.gz", rows)
            label_manifest.append({**source["sample"], "vcf": str(args.output.resolve() / name)})
            for member in (name, f"{name}.tbi"):
                files[member] = digest(temporary / member)
    if (sum(totals.values()) != cohort["total_sites"] or all_classes["Somatic"] != protected_doc["count"]
            ):
        raise ValueError("Frozen cohort count or weak classes do not reconcile")
    return label_manifest, {"policy": POLICY, "status": "WEAK_LABELS_FOR_PILOT",
                           "qualified_supervised_labels": 0, "pilot_only": True,
                           "reference": "GRCh38", "reference_sha256": review["reference_sha256"],
                           "missing_classes": sorted(set(LABELS) - set(all_classes)),
                           "samples_scanned": len(flow),
                           "samples_with_labels": len(label_manifest), "total_sites": sum(totals.values()),
                           "by_class": all_classes, "selected": sum(all_classes.values()),
                           "unlabelled": sum(totals.values()) - sum(all_classes.values()),
                           "by_kind_and_route": totals, "by_sample": flow, "vcf_sha256": files,
                           "inputs_sha256": {str(f): digest(f) for f in (
                               args.cohort, path, args.protected, review_path, identity_path, Path(__file__),
                               Path(__file__).with_name("audit_wes_reference_opportunity.py")
                           )}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cohort", "candidates", "protected", "review", "identity", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--protected-sha256", required=True)
    parser.add_argument("--accept-weak-label-pilot", action="store_true", required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    with TemporaryDirectory(prefix=".weak-labels-", dir=args.output.parent) as directory:
        temporary = Path(directory) / "bundle"
        temporary.mkdir(mode=0o700)
        manifest, receipt = collect(args, temporary)
        (temporary / "weak-pilot.samples.json").write_text(json.dumps(
            {"schema_version": 1, "samples": manifest}, indent=2, sort_keys=True) + "\n")
        receipt["samples_sha256"] = digest(temporary / "weak-pilot.samples.json")
        (temporary / "weak-label-receipt.json").write_text(json.dumps(
            receipt, indent=2, sort_keys=True) + "\n")
        temporary.rename(args.output)


if __name__ == "__main__":
    main()
