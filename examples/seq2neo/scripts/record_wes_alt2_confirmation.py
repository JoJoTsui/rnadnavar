#!/usr/bin/env python3
"""Record the independent WES ALT2 confirmation decision and frozen protocol."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import re
import tempfile
from bisect import bisect_right
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

from audit_wes_alt2_evidence import write_json
from replay_wes_alt2_inventory import bind, sha256

STUDY_SCHEMA = "wes_alt2_study_report.v1"
RECEIPT_SCHEMA = "wes_alt2_confirmation_receipt.v1"
DECISION_SCHEMA = "wes_alt2_confirmation_decision.v1"
MODALITIES = ("dna", "dna-rna")
TREATMENTS = {"negatives", "negatives_and_positives"}
COMPARATOR_RULE = "min_final_vcf_qual_at_exactly_two_tumor_dna_alt_records"
IDENTITY_FIELDS = ("sample_ids", "donors", "cell_lines", "replicate_groups")
RELEASES = (
    "purpose-bound full-cohort dataset build and merge release",
    "separate full-cohort training release",
    "independent panel scoring and evaluation release",
)
EXPLORATORY = "External WES evidence remains exploratory and outside confirmation."


def bound_json(path, expected, schema):
    path = Path(path).resolve(strict=True)
    data = path.read_bytes()
    actual = hashlib.sha256(data).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: SHA-256 mismatch")
    value = json.loads(data)
    if not isinstance(value, dict) or value.get("schema") != schema:
        raise ValueError(f"{path}: expected {schema}")
    return value, {"path": str(path), "sha256": actual}


def from_binding(record, base, schema):
    return bound_json(base / record["path"], record["sha256"], schema)


def study_inputs(path, expected):
    report, report_bound = bound_json(path, expected, STUDY_SCHEMA)
    if (report["run_class"] != "pilot" or report["confirmation_scoring_approved"] is not False
            or report["verdict"] not in {"hold", "inconclusive", "scale"}):
        raise ValueError("a pilot study verdict without confirmation scoring approval is required")
    prerequisites = {
        "packet": "wes_alt2_study_packet.v1",
        "handoff": "wes_alt2_handoff_receipt.v1",
        "runtime": "wes-alt2-phase3-runtime-v1",
    }
    inputs = {"study_report": report_bound}
    documents = {}
    for name, schema in prerequisites.items():
        documents[name], inputs[name] = from_binding(report[name], path.parent, schema)
    packet, handoff, runtime = (documents[name] for name in prerequisites)
    if (packet["run_class"] != "pilot" or packet["training_approved"] is not False
            or handoff["run_class"] != "pilot" or handoff["training_approved"] is not False
            or handoff["state"] not in {"hold", "feasible"}
            or packet["state"] not in {"hold", "frozen"}
            or runtime["status"] not in {"blocked", "qualified"}):
        raise ValueError("study prerequisite scope or state is invalid")
    for name in ("handoff", "runtime"):
        if packet["inputs"][name]["sha256"] != inputs[name]["sha256"]:
            raise ValueError(f"study packet and report bind different {name} artifacts")
    reasons = report["reasons"]
    if (not isinstance(reasons, list) or any(not isinstance(item, str) or not item for item in reasons)
            or len(set(reasons)) != len(reasons)):
        raise ValueError("invalid pilot gate reasons")
    expected_reasons = list(handoff["reasons"]) if handoff["state"] == "hold" else []
    if runtime["status"] == "blocked":
        expected_reasons.append("runtime_qualification_blocked")
    if packet["state"] == "hold":
        if (report["verdict"] != "hold" or packet["reasons"] != reasons
                or not set(expected_reasons) <= set(reasons) or not reasons):
            raise ValueError("held packet and pilot decision disagree")
    elif expected_reasons or handoff["state"] != "feasible" or runtime["status"] != "qualified":
        raise ValueError("frozen packet requires a feasible handoff and qualified runtime")
    if report["verdict"] != "scale" and not reasons:
        raise ValueError("held or inconclusive pilot must identify a gate")
    return report, packet, handoff, runtime, inputs


def decision_for(report, packet, handoff, runtime):
    decision = {
        "schema": DECISION_SCHEMA,
        "pilot_verdict": report["verdict"],
        "reasons": report["reasons"],
        "gates": {"packet": packet["state"], "handoff": handoff["state"], "runtime": runtime["status"]},
        "HCC1395_WES": "development",
        "external_WES": "exploratory_only",
        "required_releases": list(RELEASES),
        "confirmation_scoring_approved": False,
    }
    if "scoring" in report:
        decision["gates"]["scaling"] = report["scoring"]["scaling"]
        decision["gates"]["treatments"] = {
            arm: {
                "primary_pass": row["primary_pass"], "scaling": row["scaling"],
                "modalities": {name: {key: arm_data[key] for key in ("primary_pass", "scaling")}
                               for name, arm_data in row["modalities"].items()},
            }
            for arm, row in report["scoring"]["treatments"].items()
        }
    return decision



def nonblank(value):
    return isinstance(value, str) and bool(value.strip())


def identity_values(value, fields):
    result = {}
    for field in fields:
        values = value[field]
        if not isinstance(values, list) or not all(nonblank(item) for item in values):
            raise ValueError(f"invalid biological identity field: {field}")
        result[field] = {item.strip().casefold() for item in values}
        if len(result[field]) != len(values):
            raise ValueError(f"duplicate biological identity: {field}")
    return result


def source_identity(parent, record, base):
    doc, bound = from_binding(record, base, "candidate_vcf.wes_alt2_biological_identity.v1")
    if (doc["cohort_id"] != parent["cohort_id"]
            or doc["protocol_sha256"] != parent["frame"]["protocol"]["sha256"]):
        raise ValueError("biological identity differs from its frozen scoring population")
    return identity_values(doc, IDENTITY_FIELDS[1:]), bound


def frozen_pilot(report, packet, inputs):
    scoring = report["scoring"]

    def passes(result):
        return result["primary_pass"] is True and result["scaling"] == "pass"

    winners = [
        name for name, result in scoring["treatments"].items()
        if passes(result) and set(result["modalities"]) == set(MODALITIES)
        and all(passes(row) for row in result["modalities"].values())
    ]
    if (not winners or not set(winners) <= TREATMENTS
            or sorted(winners) != sorted(report["passing_arms"]) or report["reasons"]):
        raise ValueError("scale requires the same passing pilot treatment in both modalities")
    lock, inputs["scoring_lock"] = from_binding(
        packet["inputs"]["scoring_lock"], Path(inputs["packet"]["path"]).parent, "candidate_vcf.wes_alt2_lock.v2")
    if scoring["lock"]["sha256"] != inputs["scoring_lock"]["sha256"]:
        raise ValueError("pilot scorer used a different locked protocol")
    fit, inputs["comparator_fit"] = from_binding(
        lock["fit"], Path(inputs["scoring_lock"]["path"]).parent, "candidate_vcf.wes_alt2_fit.v2")
    rules = fit["selected_rules"]
    if (set(rules) != set(MODALITIES) or any(
            not isinstance(rule, dict) or rule.get("kind") != COMPARATOR_RULE
            or not numeric(rule.get("min_alt2_qual")) or rule["min_alt2_qual"] < 0
            for rule in rules.values())):
        raise ValueError("passing pilot requires an eligible frozen comparator rule in each modality")
    pilot_ids, inputs["pilot_identity"] = source_identity(
        lock, lock["biological_identity"], Path(inputs["scoring_lock"]["path"]).parent)
    development_ids, inputs["development_identity"] = source_identity(
        fit, fit["inputs"]["biological_identity"], Path(inputs["comparator_fit"]["path"]).parent)
    return winners, lock, fit, pilot_ids, development_ids


def freeze_operating_point(report, treatment, fit, base):
    provenance = report["evaluation_provenance"]

    def model_contract(name):
        model, bound = from_binding(provenance[name]["model_contract"], base,
                                    "candidate_vcf.wes_alt2_model_contract.v1")
        if (not is_digest(model["checkpoint_sha256"]) or not is_digest(model["output_policy_sha256"])
                or not isinstance(model["prediction_policy"], dict) or not model["prediction_policy"]):
            raise ValueError(f"invalid frozen model contract: {name}")
        return {key: model[key] for key in ("checkpoint_sha256", "output_policy_sha256", "prediction_policy")} | {
            "model_contract": bound}

    return {
        "treatment": {name: model_contract(f"{treatment}/{name}") for name in MODALITIES},
        "matched_control": {name: model_contract(f"anchors_only/{name}") for name in MODALITIES},
        "frozen_comparator": {"model": model_contract("frozen_model"), "rules": fit["selected_rules"]},
    }


def verify_panel(args, report, packet, inputs):
    if args.panel is None or not args.panel_sha256:
        raise ValueError("passing pilot requires --panel and --panel-sha256")
    panel, inputs["panel"] = bound_json(args.panel, args.panel_sha256, "wes_alt2_confirmation_panel.v1")
    winners, lock, fit, pilot_ids, development_ids = frozen_pilot(report, packet, inputs)
    cohort = panel["cohort_id"]
    if (not nonblank(cohort) or cohort.strip().casefold() in
            {source["cohort_id"].strip().casefold() for source in (lock, fit)}
            or panel["reference_build"] != "GRCh38" or panel["treatment"] not in winners):
        raise ValueError("panel requires a distinct cohort ID, GRCh38, and a single passing pilot treatment")

    base = args.panel.parent
    registry, inputs["exclusion_registry"] = from_binding(
        panel["exclusion_registry"], base, "wes_alt2_confirmation_exclusions.v1")
    groups = registry["groups"]
    roles = {"training", "development", "pilot", "external_exploratory"}
    if set(groups) != roles:
        raise ValueError("exclusion registry must declare training, development, pilot and external exploratory groups")
    excluded = {field: set() for field in IDENTITY_FIELDS}
    for role, group in groups.items():
        identities = identity_values(group, IDENTITY_FIELDS)
        if role != "external_exploratory" and not (identities["donors"] or identities["cell_lines"]):
            raise ValueError(f"{role} exclusion group lacks biological identities")
        for field, values in identities.items():
            excluded[field].update(values)
    for source in (pilot_ids, development_ids):
        for field, values in source.items():
            excluded[field].update(values)

    protected = panel["protected_strata"]
    if ("INDEL" not in protected or "low_vaf_snv" not in protected or set(protected) & {"ALT2", "SNV"}
            or not all(nonblank(name) and nonblank(value) for name, value in protected.items())):
        raise ValueError("declare definitions for indels, low-VAF SNVs and other protected strata")
    endpoints = ("ALT2", "SNV")
    margin = panel["recall_margin"]
    if (set(margin) != {*endpoints, "rationale"} or not nonblank(margin["rationale"])
            or any(not numeric(margin[key]) or not 0 <= margin[key] < 1 for key in endpoints)):
        raise ValueError("declare absolute recall-loss margins for ALT2 and SNV with a rationale")
    limits = panel["power_limits"]
    uncertainty = panel["uncertainty"]
    if (not nonblank(limits) or not numeric(uncertainty["confidence"])
            or not 0 < uncertainty["confidence"] < 1
            or not integer(uncertainty["replicates"], minimum=1)
            or not integer(uncertainty["seed"], minimum=0)):
        raise ValueError("declare confidence, replicates, seed and remaining power limits")

    lock_root = Path(inputs["scoring_lock"]["path"]).parent
    reference = {}
    for name in ("reference", "reference_fai"):
        reference[name] = authenticate_reference(lock["frame"][name], lock_root)
        inputs[name] = reference[name]
    lengths = reference_lengths(Path(reference["reference_fai"]["path"]))
    method = lock["rule"]["evidence_method"]
    low_vaf = panel["low_vaf_snv_policy"]
    if (not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.]*", low_vaf["info_field"])
            or not numeric(low_vaf["upper_exclusive"]) or not 0 < low_vaf["upper_exclusive"] <= 1):
        raise ValueError("declare the truth VAF INFO field and exclusive low-VAF bound")
    subjects, totals, bases = panel_subjects(panel, base, excluded, protected, reference, lengths, low_vaf, method)
    clusters = independent_clusters(subjects)
    # Pool exact sample-allele pairs. The inverse count gives granularity, rather than statistical power.
    resolution = {
        modality: {name: {
            "eligible_truth": count,
            "one_truth_allele": 1 / count,
            "max_net_lost_truth_alleles": int(Decimal(str(margin[name])) * count),
        } for name, count in counts.items() if name in endpoints}
        for modality, counts in totals.items()
    }
    return {
        "schema": "wes_alt2_confirmation_protocol.v1",
        "cohort_id": cohort, "reference_build": panel["reference_build"], "reference": reference,
        "treatment": panel["treatment"], "subjects": subjects,
        "operating_point": freeze_operating_point(report, panel["treatment"], fit, args.study_report.parent),
        "allele_matching": {
            "territory": "require_entire_original_REF_span_before_normalization",
            "normalization": "left-align and split alleles against the locked reference; match allele-equivalent variants",
            "truth_population": "all eligible model-independent truth, including alleles missed by every query",
            "alt2_definition": "exactly two accepted tumor-DNA alignment records carrying the allele",
            "alt2_evidence_method": method,
        },
        "eligible_truth": totals, "sample_callable_bases": bases,
        "recall_margin": margin, "recall_margin_resolution": resolution,
        "paired_comparison": {
            "unit": "sample and normalized allele", "modalities": list(MODALITIES),
            "comparators": ["matched_control", "frozen_comparator"], "same_treatment_in_both": True,
            "report_by": ["modality", "subject", "assay_conditions", "stratum"],
            "report": ["TP", "FP", "FN", "gained_exact_truth_alleles", "lost_exact_truth_alleles",
                       "paired_absolute_recall_difference"],
            "recall_preservation": "lower bound of paired treatment minus control recall must meet each negative margin",
            "fp_burden": "ALT2 FPs per million sample-callable bases; report absolute and relative paired reductions",
            "fp_target": "lower ALT2 FP burden than control and at least 20% fewer ALT2 FPs than the eligible frozen comparator",
            "frozen_comparator_eligibility": "preserve the unfiltered frozen model's SNV truth and meet control ALT2 and SNV recall",
            "zero_comparator_fps": "incremental reduction inconclusive",
        },
        "protected_strata": protected, "low_vaf_snv_policy": low_vaf,
        "uncertainty": {
            **uncertainty, "method": "paired cluster bootstrap with donor or cell-line resampling",
            "independent_clusters": clusters,
            "interval_estimable_from_clusters": clusters > 1,
            "intervals": "paired percentile intervals for recall difference and FP burden reduction",
            "recall_gate_bound": "one-sided lower percentile at 1 minus confidence; all recall gates must pass",
            "insufficient_clusters": "report descriptive paired counts and an inconclusive uncertainty gate",
        },
        "power_limits": limits,
        "HCC1395_WES": "development",
        "external_WES": "exploratory_only",
        "required_releases": list(RELEASES),
        "confirmation_scoring_approved": False,
    }


def reference_lengths(path):
    lengths = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            contig, length, *_ = line.rstrip("\n").split("\t")
            if not contig or contig in lengths or int(length) <= 0:
                raise ValueError("invalid confirmation reference FAI")
            lengths[contig] = int(length)
    return lengths



def authenticate_reference(record, base):
    path = (base / record["path"]).resolve(strict=True)
    before = path.stat()
    if "size" in record and record["size"] != before.st_size:
        raise ValueError("frozen pilot reference size changed")
    expected = record.get("sha256")
    if expected is None:
        observed = {"size": before.st_size, "inode": before.st_ino,
                    "mtime_ns": before.st_mtime_ns, "resolved": str(path)}
        if any(record[key] != value for key, value in observed.items()):
            raise ValueError("frozen pilot reference metadata changed")
    actual = sha256(path)
    after = path.stat()
    if (expected is not None and actual != expected) or (
            before.st_size, before.st_ino, before.st_mtime_ns
    ) != (after.st_size, after.st_ino, after.st_mtime_ns):
        raise ValueError("frozen pilot reference changed")
    return {"path": str(path), "sha256": actual}


def independent_clusters(subjects):
    line_donors = {}
    owners = {}
    for subject in subjects:
        identity = subject["identity"]
        donor = (identity["donor"] or "").strip().casefold()
        line = (identity["cell_line"] or "").strip().casefold()
        if donor and line and line_donors.setdefault(line, donor) != donor:
            raise ValueError("cell line maps to multiple declared donors")
    for subject in subjects:
        identity = subject["identity"]
        line = (identity["cell_line"] or "").strip().casefold()
        donor = (identity["donor"] or "").strip().casefold() or line_donors.get(line)
        owner = ("donor", donor) if donor else ("cell_line", line)
        replicate = identity["replicate_group"].strip().casefold()
        if owners.setdefault(replicate, owner) != owner:
            raise ValueError("replicate group maps to more than one biological subject")
    return len(set(owners.values()))


def territory(path, lengths):
    opener = gzip.open if path.suffix == ".gz" else open
    intervals = defaultdict(list)
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            contig, start, end, *_ = line.rstrip("\n").split("\t")
            start, end = int(start), int(end)
            rows = intervals[contig]
            if not (rows[-1][1] if rows else 0) <= start < end <= lengths.get(contig, 0):
                raise ValueError("confirmation callable BED contains invalid, unordered or overlapping intervals")
            rows.append((start, end))
    return intervals


def truth_counts(artifacts, subject, intervals, protected, low_vaf, method, reference):
    evidence_path = Path(artifacts["alt2_evidence"]["path"])
    evidence, _ = bound_json(evidence_path, artifacts["alt2_evidence"]["sha256"],
                             "candidate_vcf.wes_alt2_evidence.v1")
    if (evidence["model_independent"] is not True or evidence["method"] != method
            or evidence["tumor_sample"] != subject["sample_id"]
            or evidence["reference_fai_sha256"] != reference["reference_fai"]["sha256"]
            or not nonblank(evidence["tumor_alignment"])):
        raise ValueError("ALT2 evidence subject, reference or method differs from the frozen protocol")
    counts_bound = bind((evidence_path.parent / evidence["counts"]).resolve(strict=True), evidence["counts_sha256"])
    starts = {chrom: [start for start, _ in spans] for chrom, spans in intervals.items()}

    def callable_key(chrom, pos, ref):
        index = bisect_right(starts.get(chrom, ()), pos - 1) - 1
        return index >= 0 and pos - 1 + len(ref) <= intervals[chrom][index][1]

    alt_counts = {}
    count_path = Path(counts_bound["path"])
    opener = gzip.open if count_path.suffix == ".gz" else open
    with opener(count_path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            chrom, pos, ref, alt = row["CHROM"], int(row["POS"]), row["REF"], row["ALT"]
            key = chrom, pos, ref, alt
            stored = int(row["tumor_dna_alt_count"])
            if (key in alt_counts or len(ref) != 1 or len(alt) != 1 or not valid_alleles(ref, alt)
                    or not callable_key(chrom, pos, ref) or stored < 0):
                raise ValueError(f"invalid exact SNV in frozen ALT2 evidence: {key}")
            alt_counts[key] = stored

    truth = Path(artifacts["truth_vcf"]["path"])
    opener = gzip.open if truth.suffix == ".gz" else open
    observed = dict.fromkeys(("ALT2", "SNV", *protected), 0)
    extra = set(protected) - {"INDEL", "low_vaf_snv"}
    keys = set()
    with opener(truth, "rt", encoding="utf-8") as handle:
        header = False
        for line in handle:
            if line.startswith("#"):
                header |= line.startswith("#CHROM\tPOS\t")
                continue
            chrom, pos, _, ref, alt, _, filt, info, *_ = line.rstrip("\n").split("\t")
            pos = int(pos)
            key = chrom, pos, ref, alt
            snv = len(ref) == len(alt) == 1
            indel = (len(ref) == 1 and alt.startswith(ref)) or (len(alt) == 1 and ref.startswith(alt))
            if (not header or filt != "PASS" or key in keys or not valid_alleles(ref, alt)
                    or not (snv or indel) or not callable_key(chrom, pos, ref)):
                raise ValueError(f"invalid eligible canonical truth allele: {key}")
            keys.add(key)
            info_items = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
            tags = set(filter(None, info_items.get("WES_ALT2_STRATA", "").split(",")))
            if not tags <= extra:
                raise ValueError(f"undeclared protected truth strata: {key}")
            for tag in tags:
                observed[tag] += 1
            if snv:
                if key not in alt_counts:
                    raise ValueError(f"missing exact tumor-DNA evidence for truth allele: {key}")
                observed["SNV"] += 1
                observed["ALT2"] += alt_counts[key] == 2
                vaf = float(info_items[low_vaf["info_field"]])
                if not math.isfinite(vaf) or not 0 <= vaf <= 1:
                    raise ValueError(f"invalid truth VAF: {key}")
                observed["low_vaf_snv"] += vaf < low_vaf["upper_exclusive"]
            else:
                observed["INDEL"] += 1
    return observed, counts_bound


def valid_alleles(ref, alt):
    return bool(ref and alt and ref != alt and set(ref + alt) <= set("ACGT"))


def panel_subjects(panel, base, excluded, protected, reference, lengths, low_vaf, method):
    subjects = []
    seen = set()
    totals = {modality: dict.fromkeys(("ALT2", "SNV", *protected), 0) for modality in MODALITIES}
    bases = 0
    for raw in panel["subjects"]:
        identity = {key: raw[key] for key in ("sample_id", "donor", "cell_line", "replicate_group")}
        if (not nonblank(identity["sample_id"]) or not nonblank(identity["replicate_group"])
                or not any(nonblank(identity[key]) for key in ("donor", "cell_line"))
                or any(identity[key] is not None and not nonblank(identity[key]) for key in identity)
                or raw["role"] != "confirmation"):
            raise ValueError("invalid independent subject identity or confirmation role")
        keys = {plural: value.strip().casefold() for plural, value in
                zip(IDENTITY_FIELDS, identity.values(), strict=True) if value is not None}
        sample = keys["sample_ids"]
        if (sample in seen or any(value in excluded[field] for field, value in keys.items())
                or any("hcc1395" in re.sub(r"[^a-z0-9]", "", value) for value in keys.values())):
            raise ValueError("confirmation subject overlap with a prior or exploratory cohort")
        seen.add(sample)
        assay = raw["assay"]
        if (not isinstance(assay, dict) or len(assay) < 2 or not nonblank(assay.get("name"))
                or not all(nonblank(key) and nonblank(value) for key, value in assay.items())):
            raise ValueError("identify the assay and its conditions for every confirmation sample")
        artifacts = {name: bind((base / raw[name]["path"]).resolve(strict=True), raw[name]["sha256"])
                     for name in ("callable_bed", "truth_vcf", "alt2_evidence")}
        denominator, artifact = from_binding(raw["denominators"], base, "wes_alt2_confirmation_denominators.v1")
        intervals = territory(Path(artifacts["callable_bed"]["path"]), lengths)
        observed_bases = sum(end - start for spans in intervals.values() for start, end in spans)
        if (denominator["model_independent"] is not True or denominator["sample_id"] != identity["sample_id"]
                or denominator["reference_build"] != panel["reference_build"]
                or denominator["inputs"] != {name: value["sha256"] for name, value in
                                              (artifacts | reference).items()}
                or not integer(denominator["callable_bases"], minimum=1)
                or denominator["callable_bases"] != observed_bases
                or denominator["membership_fixed_before_normalization"] is not True):
            raise ValueError("truth denominators do not bind this subject, reference and callable territory")
        counts = denominator["eligible_truth"]
        if set(counts) != set(MODALITIES):
            raise ValueError("provide eligible truth counts for both modalities")
        for modality in MODALITIES:
            values = counts[modality]
            if (set(values) != set(totals[modality]) or not all(integer(count, minimum=0) for count in values.values())
                    or values["ALT2"] > values["SNV"] or values["low_vaf_snv"] > values["SNV"]):
                raise ValueError("invalid eligible or protected truth counts")
            for name, count in values.items():
                totals[modality][name] += count
        if counts[MODALITIES[0]] != counts[MODALITIES[1]]:
            raise ValueError("modalities must use the same eligible truth population")
        observed_counts, count_source = truth_counts(artifacts, identity, intervals, protected, low_vaf, method, reference)
        if counts[MODALITIES[0]] != observed_counts:
            raise ValueError("declared eligible truth counts differ from the exact callable truth and ALT2 evidence")
        bases += observed_bases
        subjects.append({
            "role": raw["role"], "identity": identity, "assay": assay, "artifacts": artifacts,
            "denominators": artifact, "alt2_counts": count_source, "callable_bases": observed_bases,
            "eligible_truth": counts,
        })
    if any(not counts["ALT2"] or not counts["SNV"] for counts in totals.values()):
        raise ValueError("confirmation requires a positive ALT2 and SNV truth denominator")
    return subjects, totals, bases


def integer(value, *, minimum):
    return isinstance(value, int) and not isinstance(value, bool) and value >= minimum


def numeric(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def is_digest(value):
    return isinstance(value, str) and re.fullmatch(r"[a-f0-9]{64}", value) is not None


def render(decision, protocol):
    lines = [
        "# WES ALT2 independent confirmation",
        "", f"Pilot verdict **{decision['pilot_verdict']}**.",
        "", "HCC1395 WES remains development evidence.", EXPLORATORY,
        "", "## Pilot gates", "",
    ]
    lines.extend(f"- {name.replace('_', ' ').capitalize()} → {value}"
                 for name, value in decision["gates"].items() if isinstance(value, str))
    lines.extend(f"- `{note}`" for note in decision["reasons"])
    if protocol is not None:
        lines.extend(["", "## Frozen confirmation", "",
                      f"The protocol freezes treatment `{protocol['treatment']}` for both modalities.",
                      "The operating point, territories, uncertainty method, and paired endpoints are in `protocol.json`."])
    else:
        lines.extend(["", "The pilot did not justify an independent scoring plan."])
    lines.extend(["", "## Separate releases required", ""])
    lines.extend(f"- {release.capitalize()}" for release in RELEASES)
    return "\n".join(lines) + "\n"


def write_confirmation(args):
    if args.outdir.exists() or args.outdir.is_symlink():
        raise ValueError("confirmation output directory must be fresh")
    report, packet, handoff, runtime, inputs = study_inputs(args.study_report, args.study_report_sha256)
    if "scoring" in report:
        scoring, inputs["scoring"] = bound_json(
            args.study_report.with_name("scoring.json"), report["scoring_artifacts"]["scoring.json"],
            "candidate_vcf.wes_alt2_report.v1")
        scoring_verdict = {"scale": "pass", "inconclusive": "inconclusive", "hold": "fail"}
        if scoring != report["scoring"] or scoring["scaling"] != scoring_verdict[report["verdict"]]:
            raise ValueError("pilot verdict disagrees with the bound scoring result")
    decision = decision_for(report, packet, handoff, runtime)
    protocol = None
    if report["verdict"] == "scale":
        protocol = verify_panel(args, report, packet, inputs)
    args.outdir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".wes-alt2-confirmation-", dir=args.outdir.parent) as directory:
        stage = Path(directory) / "confirmation"
        stage.mkdir()
        write_json(stage / "decision.json", decision)
        if protocol is not None:
            write_json(stage / "protocol.json", protocol)
        (stage / "confirmation.md").write_text(render(decision, protocol), encoding="utf-8")
        receipt = {
            "schema": RECEIPT_SCHEMA, "run_class": "pilot", "state": "protocol_locked" if protocol is not None else report["verdict"],
            "confirmation_scoring_approved": False, "inputs": inputs,
            "outputs": {path.name: {"sha256": sha256(path)} for path in sorted(stage.iterdir())},
            "implementation_sha256": sha256(Path(__file__)), "python": platform.python_version(),
        }
        write_json(stage / "receipt.json", receipt)
        os.rename(stage, args.outdir)
    return receipt["state"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study-report", type=Path, required=True)
    parser.add_argument("--study-report-sha256", required=True)
    parser.add_argument("--panel", type=Path)
    parser.add_argument("--panel-sha256")
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    try:
        state = write_confirmation(args)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")
    print(json.dumps({"state": state, "confirmation_scoring_approved": False}))
    return 0 if state == "protocol_locked" else 2


if __name__ == "__main__":
    raise SystemExit(main())
