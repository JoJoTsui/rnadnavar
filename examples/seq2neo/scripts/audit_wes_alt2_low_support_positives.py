#!/usr/bin/env python3
"""Audit low-support released workflow Somatic observations without admitting labels."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import tempfile
from collections import Counter
from pathlib import Path

from audit_wes_alt2_evidence import depth_band
from prepare_wes_alt2_review_packet import (
    BASEQ,
    EXCLUDED_FLAGS,
    MAPQ,
    command,
    file_stat,
    observation,
    pileup,
    released_pools,
)
from project_wes_alt2_split_balance import people, unique_json
from replay_wes_alt2_inventory import (
    MAX_PRIMARY_DEPTH,
    MAX_PRIMARY_VAF,
    MIN_NORMAL_DEPTH,
    MIN_PRIMARY_DEPTH,
    MIN_PRIMARY_VAF_EXCLUSIVE,
    TRAIN,
    bind,
    sha256,
)
from replay_wes_alt2_normal_coverage import read_bound

MAX_SOURCE_KEYS = 512
KEY = ("CHROM", "POS", "REF", "ALT")
SOMATIC = "Somatic"
SIDES = ("source", "alternate")
TISSUES = ("tumor", "normal")
ROLES = tuple(f"{side}_{tissue}" for side in SIDES for tissue in TISSUES)
TABLE = "observations.tsv"
BASES = {"A", "C", "G", "T"}


def released_inputs(args):
    split, split_binding = read_bound(args.split_plan.resolve(), {"sha256": args.split_plan_sha256})
    plan = json.loads(split, object_pairs_hook=unique_json)["split_readiness"]
    declarations = {"train_pool": plan["train_pool"], "reserved": plan["reserved_pool"]}
    pools, pool_bindings = released_pools({"inputs": {"sample_pools": declarations}})
    patient_declaration = plan["patient_manifest"]
    raw, patient_binding = read_bound(Path(patient_declaration["path"]), patient_declaration)
    patients = people(raw)
    source, alternate = args.source_sample, args.alternate_sample
    train, reserved = pools["train_pool"], pools["reserved"]
    if not train.keys().isdisjoint(reserved) or not train.keys() | reserved.keys() <= patients.keys():
        raise ValueError("released pool has ambiguous aliases or incomplete patient identities")
    held = {patients[alias][1] for alias in reserved}
    if (source == alternate or source not in train or alternate not in train
            or patients[source][1] != patients[alternate][1] or patients[source][1] in held):
        raise ValueError("selected aliases must be distinct released samples of the same donor outside reserved")
    root = Path(pool_bindings["train_pool"]["path"]).parent
    vcfs, alignments, bindings = {}, {}, {}
    for side, alias in zip(SIDES, (source, alternate), strict=True):
        row = train[alias]
        path = (root / row["vcf"]).resolve(strict=True)
        vcfs[side] = path
        bindings[side] = bind(path, getattr(args, side + "_vcf_sha256"))
        for tissue in TISSUES:
            alignment = (root / row[f"{tissue}_dna"]).resolve(strict=True)
            alignments[f"{side}_{tissue}"] = {"path": str(alignment), **file_stat(alignment)}
    if (vcfs["source"].samefile(vcfs["alternate"])
            or len({(entry["device"], entry["inode"]) for entry in alignments.values()}) != len(ROLES)):
        raise ValueError("the two released VCFs and all four alignments must refer to distinct files")
    return vcfs, alignments, {
        "split_plan": split_binding, "pools": pool_bindings, "patient_manifest": patient_binding,
        "released_vcfs": bindings,
        "alias_projects": {side: patients[alias][0] for side, alias in zip(SIDES, (source, alternate), strict=True)},
    }


def workflow_vcf(path):
    complete_somatic, snvs = 0, {}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, position, _, ref, alt, _, state, *_ = line.split("\t")
            complete_somatic += state == SOMATIC
            if chrom not in TRAIN or ref not in BASES or alt not in BASES or ref == alt:
                continue
            position = int(position)
            key = (chrom, position, ref, alt)
            if position < 1 or key in snvs:
                raise ValueError(f"{path}: invalid or duplicate exact train-chromosome SNV")
            snvs[key] = state
    return complete_somatic, snvs


def ordered_source_keys(vcf):
    source = sorted(key for key, state in vcf.items() if state == SOMATIC)
    # Freeze by exact allele before any alignment observation. The minimum hash
    # ordering removes the dependence on VCF traversal or chromosome sort order.
    if len(source) > MAX_SOURCE_KEYS:
        source = sorted(source, key=lambda key: hashlib.sha256(
            ("wes-alt2-low-support-v1\t" + "\t".join(map(str, key))).encode("utf-8"),
        ).digest())[:MAX_SOURCE_KEYS]
    return sorted(source)


def site_lines(keys):
    loci = {}
    for chrom, pos, ref, _ in keys:
        if loci.setdefault((chrom, pos), ref) != ref:
            raise ValueError(f"frozen workflow records disagree on reference at {chrom}:{pos}")
    return loci, "".join(f"{chrom}\t{pos - 1}\t{pos}\n" for chrom, pos in sorted(loci))


def measure(args, work, alignments, side, keys):
    if not keys:
        return {}, {}
    loci, body = site_lines(keys)
    bed = work / f"{side}.bed"
    bed.write_text(body)
    found, provenance = {}, {}
    for tissue in TISSUES:
        role = f"{side}_{tissue}"
        alignment = Path(alignments[role]["path"])
        reads = work / f"{role}.bam"
        found[role], receipt = pileup(args.samtools, alignment, bed, args.reference, reads, loci)
        provenance[role] = {**receipt, "intervals_sha256": sha256(bed)}
        reads.unlink()
    return found, provenance


def exact_observations(found, side, key):
    chrom, pos, _, alt = key
    return {f"{side}_{tissue}": observation(found[f"{side}_{tissue}"].get((chrom, pos)), alt) for tissue in TISSUES}


def source_status(tumor, normal):
    if tumor[0] == "":
        return "no_usable_tumor"
    if tumor[1] != 2:
        return "tumor_not_alt2"
    if normal[1] not in ("", 0):
        return "normal_alt_observed"
    if normal[0] == "" or normal[0] < MIN_NORMAL_DEPTH:
        return "insufficient_normal"
    return "primary_baq_low_support"


def alternate_status(tumor, normal):
    if normal[1] not in ("", 0):
        return "normal_alt_observed"
    if tumor[0] == "" or normal[0] == "":
        return "no_usable_pileup"
    if normal[0] < MIN_NORMAL_DEPTH or tumor[1] < 2:
        return "insufficient"
    return "adequate_exact_alt"


def append_observations(row, evidence):
    for role, values in evidence.items():
        row.update({f"{role}_{name}": value for name, value in zip(("depth", "alt", "status"), values, strict=True)})


def audited_rows(args, work, vcfs, alignments):
    source_total, source_vcf = workflow_vcf(vcfs["source"])
    alternate_total, alternate_vcf = workflow_vcf(vcfs["alternate"])
    selected = ordered_source_keys(source_vcf)
    source_counts, source_binding = measure(args, work, alignments, "source", selected)
    result, leads, source_states, alt_states, tier_counts, band_counts, alt_filters = [], [], Counter(), Counter(), Counter(), Counter(), Counter()
    for key in selected:
        evidence = exact_observations(source_counts, "source", key)
        tumor, normal = (evidence[f"source_{tissue}"] for tissue in TISSUES)
        status = source_status(tumor, normal)
        source_states[status] += 1
        row = {**dict(zip(KEY, key, strict=True)), "source_sample_id": args.source_sample,
               "alternate_sample_id": args.alternate_sample,
               "source_workflow_filter": SOMATIC, "alternate_workflow_filter": alternate_vcf.get(key, "no_record"),
               "source_screen_status": status, "alternate_read_evidence_status": "not_examined",
               "candidate_membership": "unmeasured", "admission": "not_admitted"}
        append_observations(row, evidence)
        depth = tumor[0]
        row.update(source_tumor_vaf=round(tumor[1] / depth, 8) if depth else "",
                   source_depth_band=depth_band(depth) if depth else "unassessed",
                   source_low_support_stratum="")
        if status == "primary_baq_low_support":
            vaf = tumor[1] / depth
            tier = ("vaf_5_12_depth_20_39" if MIN_PRIMARY_DEPTH <= depth <= MAX_PRIMARY_DEPTH
                    and MIN_PRIMARY_VAF_EXCLUSIVE < vaf <= MAX_PRIMARY_VAF else "other_alt2")
            row["source_low_support_stratum"] = tier
            tier_counts[tier] += 1
            band_counts[row["source_depth_band"]] += 1
            leads.append((key, row))
        result.append(row)
    alternate_counts, alternate_binding = measure(args, work, alignments, "alternate", [key for key, _ in leads])
    for key, row in leads:
        evidence = exact_observations(alternate_counts, "alternate", key)
        status = alternate_status(*(evidence[f"alternate_{tissue}"] for tissue in TISSUES))
        row["alternate_read_evidence_status"] = status
        alt_states[status] += 1
        alt_filters[row["alternate_workflow_filter"]] += 1
        append_observations(row, evidence)

    eligible = sum(state == SOMATIC for state in source_vcf.values())
    return result, {
        "source": {
            "sample_id": args.source_sample, "whole_vcf_somatic_records": source_total,
            "train_somatic_snv_count": eligible, "recounted_train_somatic_snv_count": len(selected),
            "complete_census": len(selected) == eligible, "primary_baq_low_support_count": len(leads),
            "screen_status": dict(source_states), "primary_by_stratum": dict(tier_counts), "primary_by_depth_band": dict(band_counts),
            "selected_exact_alleles_sha256": hashlib.sha256(json.dumps(selected, separators=(",", ":")).encode()).hexdigest(),
        },
        "alternate": {
            "sample_id": args.alternate_sample, "whole_vcf_somatic_records": alternate_total,
            "train_somatic_snv_count": sum(state == SOMATIC for state in alternate_vcf.values()),
            "nominated_source_sites_measured": len(leads), "exact_workflow_filters": dict(alt_filters),
            "read_evidence_status": dict(alt_states),
        },
        "source_and_alternate_alignments": {
            role: {**summary, "indexed_pileup": (source_binding | alternate_binding).get(role)}
            for role, summary in alignments.items()
        },
    }


def run(args):
    if os.path.lexists(args.outdir):
        raise ValueError("output directory must be fresh")
    vcfs, alignments, inputs = released_inputs(args)
    reference = args.reference.resolve(strict=True)
    fai = Path(str(reference) + ".fai")
    reference_binding, fai_binding = bind(reference, args.reference_sha256), bind(fai, args.reference_fai_sha256)
    reference_stat = file_stat(reference)
    args.reference = reference
    with tempfile.TemporaryDirectory(prefix=".wes-low-support-", dir=args.outdir.parent) as directory:
        work = Path(directory)
        stage = work / "output"
        stage.mkdir(mode=0o700)
        rows, evidence = audited_rows(args, work, vcfs, alignments)
        fields = (*KEY, "source_sample_id", "alternate_sample_id", "source_workflow_filter", "alternate_workflow_filter",
                  "source_screen_status", "source_tumor_vaf", "source_depth_band", "source_low_support_stratum",
                  "alternate_read_evidence_status", "candidate_membership", "admission",
                  *(f"{role}_{field}" for role in ROLES for field in ("depth", "alt", "status")))
        table = stage / TABLE
        with table.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        if (file_stat(reference) != reference_stat or sha256(fai) != args.reference_fai_sha256
                or any(sha256(path) != getattr(args, side + "_vcf_sha256") for side, path in vcfs.items())
                or any(any(file_stat(Path(entry["path"]))[key] != entry[key] for key in ("size", "inode", "mtime_ns", "device"))
                       for entry in alignments.values())):
            raise ValueError("reference, alignment, or released VCF changed during the audit")
        document = {
            "schema": "wes_alt2_low_support_positive_audit.v1", "reference": "GRCh38",
            "scope": "exploratory same-donor exact workflow-Somatic evidence",
            "specimen_linkage_established": False, "independent_assay_established": False,
            "admitted_positive_rows": 0, "training_approved": False, "candidate_membership": "unmeasured",
            "policy": {
                "source_workflow_class": SOMATIC, "training_chromosomes": list(TRAIN),
                "maximum_source_keys": MAX_SOURCE_KEYS, "selection": "complete within cap; smallest salted SHA-256 keys otherwise",
                "min_normal_depth": MIN_NORMAL_DEPTH, "source_tumor_alt": 2, "alternate_min_tumor_alt": 2,
                "normal_alt": 0, "mapping_quality": int(MAPQ), "base_quality": int(BASEQ),
                "excluded_flags": EXCLUDED_FLAGS, "baq": True, "mate_overlap_corrected": True,
                "depth": "usable ACGT observations", "full_alignment_content_sha256": False,
            },
            "inputs": {**inputs, "reference": {**reference_binding, **reference_stat}, "reference_fai": fai_binding},
            "environment": {"python": platform.python_version(), "samtools": command([args.samtools, "--version-only"]).stdout.strip()},
            "implementation_sha256": sha256(Path(__file__)),
            "outputs": {TABLE: {"rows": len(rows), "sha256": sha256(table)}},
            **evidence,
        }
        (stage / "summary.json").write_text(json.dumps(document, sort_keys=True, indent=2, allow_nan=False) + "\n")
        if os.path.lexists(args.outdir):
            raise ValueError("output directory must be fresh")
        os.rename(stage, args.outdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for flag in ("split-plan", "reference", "outdir"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    for flag in ("split-plan-sha256", "source-sample", "alternate-sample", "source-vcf-sha256",
                 "alternate-vcf-sha256", "reference-sha256", "reference-fai-sha256"):
        parser.add_argument(f"--{flag}", required=True)
    parser.add_argument("--samtools", default="samtools")
    args = parser.parse_args()
    try:
        run(args)
    except (OSError, EOFError, ValueError, KeyError, TypeError, csv.Error) as error:
        parser.exit(2, f"low-support workflow Somatic audit failed: {error}\n")


if __name__ == "__main__":
    main()
