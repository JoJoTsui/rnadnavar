#!/usr/bin/env python3
"""Match omitted workflow ALT2 candidates to the measured unmatched gaps.

The audit binds a single SHA-256 ledger that carries the frozen anchor frame
and the omitted workflow control rows for one GRCh38 primary-train cohort.
The ledger supplies reserved patient identities and every row carries the
exact allele key [chrom, 1-based POS, REF, ALT] plus the measured evidence
used for eligibility.

The ledger is a JSON object:

    {"reference": "GRCh38",
     "reserved_patients": ["<patient id>", ...],
     "anchors": [{"sample_id": ..., "patient_id": ...,
                  "key": ["chr2", 100, "A", "G"],
                  "tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
                  "normal_depth": 30, "normal_alt": 0}, ...],
     "controls": [{"sample_id": ..., "patient_id": ...,
                   "key": ["chr2", 300, "A", "G"],
                   "tumor_depth": 30, "tumor_alt": 2, "tumor_alt_templates": 2,
                   "normal_depth": 30, "normal_alt": 0,
                   "workflow_filter": "NoConsensus", "ds_filter": "RefCall",
                   "approved_label": null, "conflict": false}, ...]}

An empty control list is valid and a nonempty anchor list is required.

Anchors are frozen approved Somatic positives with measured strict
eligibility. A control row is an omitted workflow call. A control is
count-eligible only when the caller filters and labels agree with the
omission frame (exact DS RefCall, workflow NoConsensus, no approved label,
no known competing caller support) and the measured evidence is complete:
tumor ALT exactly two, two or more distinct ALT templates, usable tumor
depth of at least two, normal depth of at least 20 and normal ALT zero.
Missing evidence leaves a control ineligible and is reported as a rejection
reason rather than an error. A paired integer depth of zero with an ALT count
of zero is measured evidence of no usable support, so it stays measured and
ineligible; every other count pair is parsed by the shared positive-depth
parser, which rejects malformed counts and booleans.

Anchors and eligible controls are matched one to one within an exact alias,
chromosome and tumor depth band (below 20, 20 to 39, 40 plus). Each group is
a complete bipartite frame, so a sorted greedy assignment maximizes the
cardinality of the group without any graph search. Tie breaking is by sorted
anchor key, then smallest absolute depth gap, then sorted control key.

The report publishes the bound input hash, the SHA-256 of the imported shared
helper source, the totals by alias and by donor, the
exact matches with both depths, the unmatched anchors with their depths, the
control rejection reasons with counts and the eligible-but-unmatched counts.
Existing matched pairs are outside the frame. The audit is exploratory only: it
publishes no label and authorizes no training.
"""

import argparse
import json
import os
import platform
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import audit_wes_alt2_cohort_low_support as cohort  # noqa: E402

digest = cohort.digest
read_bound = cohort.read_bound
parse_identity = cohort.parse_identity
parse_key = cohort.parse_key
unique_fields = cohort.unique_fields

SCHEMA = "wes_alt2_omitted_control_matches.v1"
REFERENCE = "GRCh38"
TRAIN_CHROMOSOMES = tuple(f"chr{index}" for index in range(2, 21))
EXACT_SUPPORT = 2
MINIMUM_TEMPLATES = 2
MINIMUM_TUMOR_DEPTH = 2
MINIMUM_NORMAL_DEPTH = 20
DS_REFCALL = "RefCall"
WORKFLOW_NOCONSENSUS = "NoConsensus"
BANDS = ("below_20", "20_to_39", "40_plus")
BAND_LABELS = {"below_20": "tumor depth below 20",
               "20_to_39": "tumor depth 20 to 39",
               "40_plus": "tumor depth 40 or more"}
MEASUREMENTS = ("tumor_depth", "tumor_alt", "tumor_alt_templates",
                "normal_depth", "normal_alt")
COUNT_PAIRS = (("tumor_depth", "tumor_alt"), ("normal_depth", "normal_alt"))

REJECTION_REASONS = (
    "ds_filter_not_refcall",
    "workflow_not_noconsensus",
    "approved_label_present",
    "competing_evidence",
    "tumor_evidence_missing",
    "tumor_alt_not_two",
    "tumor_alt_templates_missing",
    "insufficient_templates",
    "tumor_depth_below_two",
    "normal_evidence_missing",
    "normal_depth_below_20",
    "normal_alt_observed",
)


def depth_band(depth):
    """Return the tumor depth band of one measured depth."""
    if depth < 20:
        return "below_20"
    if depth < 40:
        return "20_to_39"
    return "40_plus"


def parse_measurement_pair(depth, alt, label, key):
    """Parse one depth and ALT count pair, keeping a measured zero pair ineligible.

    A paired integer depth of zero with an ALT count of zero is measured
    evidence of no usable support, so it is kept and reported as an
    ineligible measurement. Every other pair, including a boolean depth, is
    parsed by the shared positive-depth parser.
    """
    if type(depth) is int and type(alt) is int and depth == 0 and alt == 0:
        return 0, 0
    return cohort.parse_counts(depth, alt, label, key)


def parse_ledger(payload):
    """Parse the ledger into anchor rows, control rows and reserved patients."""
    ledger = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(ledger, dict):
        raise ValueError("expected a ledger object")
    if ledger.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")
    reserved = ledger.get("reserved_patients")
    if not isinstance(reserved, list):
        raise ValueError("expected a reserved patient list")
    reserved_patients = {parse_identity(value, "reserved patient") for value in reserved}

    anchors_raw = ledger.get("anchors")
    if not isinstance(anchors_raw, list) or not anchors_raw:
        raise ValueError("expected a nonempty anchor list")
    controls_raw = ledger.get("controls")
    if not isinstance(controls_raw, list):
        raise ValueError("expected a control list")

    aliases = {}
    seen = set()
    anchors, controls = [], []
    for kind, rows in (("anchor", anchors_raw), ("control", controls_raw)):
        for row in rows:
            if not isinstance(row, dict):
                raise ValueError("expected ledger row objects")
            sample_id = parse_identity(row.get("sample_id"), "sample")
            patient_id = parse_identity(row.get("patient_id"), "patient")
            key = parse_key(row.get("key"), kind)
            if key[0] not in TRAIN_CHROMOSOMES:
                raise ValueError(f"chromosome {key[0]} is not a primary train chromosome")
            if patient_id in reserved_patients:
                raise ValueError(f"reserved patient identity {patient_id} appears in the ledger")
            if aliases.setdefault(sample_id, patient_id) != patient_id:
                raise ValueError(f"inconsistent patient alias for {sample_id}")
            if (sample_id, key) in seen:
                raise ValueError(f"duplicate sample-allele key for {sample_id} at {key}")
            seen.add((sample_id, key))
            missing = [field for field in MEASUREMENTS if field not in row]
            if missing:
                raise ValueError(f"missing measurement fields for {sample_id} at {key}: {missing}")
            counts = {}
            for depth_field, alt_field in COUNT_PAIRS:
                depth, alt = parse_measurement_pair(row.get(depth_field),
                                                   row.get(alt_field),
                                                   depth_field[:-6], key)
                counts[depth_field] = depth
                counts[alt_field] = alt
            templates = row.get("tumor_alt_templates")
            if templates is not None and (type(templates) is not int or templates < 0):
                raise ValueError(f"expected a nonnegative integer tumor_alt_templates for {key}")
            counts["tumor_alt_templates"] = templates
            record = {"sample_id": sample_id, "patient_id": patient_id, "key": key,
                      "counts": counts, "kind": kind}
            if kind == "anchor":
                anchors.append(record)
            else:
                for field in ("workflow_filter", "ds_filter"):
                    if field not in row:
                        raise ValueError(f"missing {field} for {sample_id} at {key}")
                    value = row[field]
                    if not isinstance(value, str) or not value:
                        raise ValueError(f"expected a nonempty string {field} for "
                                         f"{sample_id} at {key}")
                if "approved_label" not in row:
                    raise ValueError(f"missing approved_label for {sample_id} at {key}")
                if "conflict" not in row:
                    raise ValueError(f"missing conflict for {sample_id} at {key}")
                conflict = row["conflict"]
                if type(conflict) is not bool:
                    raise ValueError(f"expected a boolean conflict for {sample_id} at {key}")
                approved = row["approved_label"]
                if approved is not None and not isinstance(approved, str):
                    raise ValueError(f"expected a nullable string approved_label for "
                                     f"{sample_id} at {key}")
                record.update({"workflow_filter": row["workflow_filter"],
                               "ds_filter": row["ds_filter"],
                               "approved_label": approved,
                               "conflict": conflict})
                controls.append(record)
    return anchors, controls, reserved_patients


def strict_eligibility(counts):
    """Return the strict eligibility state of one measured row."""
    if counts["tumor_depth"] is None or counts["tumor_alt"] is None:
        return False, "tumor_evidence_missing"
    if counts["tumor_depth"] < MINIMUM_TUMOR_DEPTH:
        return False, "tumor_depth_below_two"
    if counts["tumor_alt"] != EXACT_SUPPORT:
        return False, "tumor_alt_not_two"
    templates = counts["tumor_alt_templates"]
    if templates is None:
        return False, "tumor_alt_templates_missing"
    if templates < MINIMUM_TEMPLATES:
        return False, "insufficient_templates"
    if counts["normal_depth"] is None or counts["normal_alt"] is None:
        return False, "normal_evidence_missing"
    if counts["normal_depth"] < MINIMUM_NORMAL_DEPTH:
        return False, "normal_depth_below_20"
    if counts["normal_alt"] != 0:
        return False, "normal_alt_observed"
    return True, None


def control_eligibility(record):
    """Return the count-eligibility state and rejection reason of one control."""
    if record["ds_filter"] != DS_REFCALL:
        return False, "ds_filter_not_refcall"
    if record["workflow_filter"] != WORKFLOW_NOCONSENSUS:
        return False, "workflow_not_noconsensus"
    if record["approved_label"] is not None:
        return False, "approved_label_present"
    if record["conflict"]:
        return False, "competing_evidence"
    return strict_eligibility(record["counts"])


def match_pairs(anchors, controls):
    """Match anchors to eligible controls one to one within each group."""
    eligible_anchors = []
    for anchor in anchors:
        ok, reason = strict_eligibility(anchor["counts"])
        if not ok:
            raise ValueError(f"anchor {list(anchor['key'])} for {anchor['sample_id']} is not "
                             f"strictly eligible: {reason}")
        eligible_anchors.append(anchor)

    eligible_controls = []
    rejections = []
    for control in controls:
        ok, reason = control_eligibility(control)
        if ok:
            eligible_controls.append(control)
        else:
            rejections.append((control, reason))

    anchor_groups, control_groups = {}, {}
    for anchor in eligible_anchors:
        group = (anchor["sample_id"], anchor["key"][0],
                 depth_band(anchor["counts"]["tumor_depth"]))
        anchor_groups.setdefault(group, []).append(anchor)
    for control in eligible_controls:
        group = (control["sample_id"], control["key"][0],
                 depth_band(control["counts"]["tumor_depth"]))
        control_groups.setdefault(group, []).append(control)

    pairs, used_controls = [], set()
    for group in sorted(anchor_groups):
        members = sorted(anchor_groups[group], key=lambda item: item["key"])
        pool = sorted(control_groups.get(group, []), key=lambda item: item["key"])
        for anchor in members:
            available = [control for control in pool
                         if (control["sample_id"], control["key"]) not in used_controls]
            if not available:
                continue
            chosen = min(available, key=lambda control: (
                abs(anchor["counts"]["tumor_depth"] - control["counts"]["tumor_depth"]),
                control["key"]))
            used_controls.add((chosen["sample_id"], chosen["key"]))
            pairs.append({
                "sample_id": anchor["sample_id"],
                "patient_id": anchor["patient_id"],
                "somatic_key": list(anchor["key"]),
                "reference_key": list(chosen["key"]),
                "somatic_depth": anchor["counts"]["tumor_depth"],
                "reference_depth": chosen["counts"]["tumor_depth"],
            })
    pairs.sort(key=lambda pair: (pair["sample_id"], tuple(pair["somatic_key"])))
    return pairs, eligible_controls, rejections


def summarize(anchors, controls, pairs, eligible_controls, rejections):
    """Summarize aliases, donors, unmatched anchors and control rejections."""
    matched_anchor = {(pair["sample_id"], tuple(pair["somatic_key"])) for pair in pairs}
    matched_control = {(pair["sample_id"], tuple(pair["reference_key"])) for pair in pairs}

    aliases, donors = {}, {}
    for record in anchors + controls:
        alias = aliases.setdefault(record["sample_id"], {
            "patient_ids": set(), "anchors": 0, "controls": 0, "eligible_controls": 0,
            "matched_pairs": 0, "unmatched_anchors": 0})
        alias["patient_ids"].add(record["patient_id"])
        donor = donors.setdefault(record["patient_id"], {
            "aliases": set(), "anchors": 0, "controls": 0, "eligible_controls": 0,
            "matched_pairs": 0, "unmatched_anchors": 0})
        donor["aliases"].add(record["sample_id"])
        if record["kind"] == "anchor":
            alias["anchors"] += 1
            donor["anchors"] += 1
        else:
            alias["controls"] += 1
            donor["controls"] += 1

    for control in eligible_controls:
        alias = aliases[control["sample_id"]]
        alias["eligible_controls"] += 1
        donors[control["patient_id"]]["eligible_controls"] += 1

    for pair in pairs:
        aliases[pair["sample_id"]]["matched_pairs"] += 1
        donors[pair["patient_id"]]["matched_pairs"] += 1

    unmatched_anchors = []
    for anchor in sorted(anchors, key=lambda item: (item["sample_id"], item["key"])):
        if (anchor["sample_id"], anchor["key"]) in matched_anchor:
            continue
        aliases[anchor["sample_id"]]["unmatched_anchors"] += 1
        donors[anchor["patient_id"]]["unmatched_anchors"] += 1
        unmatched_anchors.append({
            "sample_id": anchor["sample_id"],
            "patient_id": anchor["patient_id"],
            "somatic_key": list(anchor["key"]),
            "somatic_depth": anchor["counts"]["tumor_depth"],
            "depth_band": depth_band(anchor["counts"]["tumor_depth"]),
        })

    eligible_unmatched = []
    for control in sorted(eligible_controls, key=lambda item: (item["sample_id"], item["key"])):
        if (control["sample_id"], control["key"]) in matched_control:
            continue
        eligible_unmatched.append({
            "sample_id": control["sample_id"],
            "patient_id": control["patient_id"],
            "reference_key": list(control["key"]),
            "reference_depth": control["counts"]["tumor_depth"],
        })

    rejection_counts = {reason: 0 for reason in REJECTION_REASONS}
    rejection_detail = []
    for control, reason in sorted(rejections, key=lambda item: (item[0]["sample_id"],
                                                                item[0]["key"])):
        rejection_counts[reason] = rejection_counts.get(reason, 0) + 1
        rejection_detail.append({
            "sample_id": control["sample_id"],
            "patient_id": control["patient_id"],
            "reference_key": list(control["key"]),
            "reason": reason,
        })

    alias_counts = {}
    for name, summary in sorted(aliases.items()):
        alias_counts[name] = {
            "patient_ids": sorted(summary["patient_ids"]),
            "anchors": summary["anchors"],
            "controls": summary["controls"],
            "eligible_controls": summary["eligible_controls"],
            "matched_pairs": summary["matched_pairs"],
            "unmatched_anchors": summary["unmatched_anchors"],
        }
    donor_counts = {}
    for name, summary in sorted(donors.items()):
        donor_counts[name] = {
            "aliases": sorted(summary["aliases"]),
            "anchors": summary["anchors"],
            "controls": summary["controls"],
            "eligible_controls": summary["eligible_controls"],
            "matched_pairs": summary["matched_pairs"],
            "unmatched_anchors": summary["unmatched_anchors"],
        }
    return {
        "aliases": alias_counts,
        "donors": donor_counts,
        "unmatched_anchors": unmatched_anchors,
        "eligible_unmatched_controls": eligible_unmatched,
        "control_rejections": {"counts": rejection_counts, "rows": rejection_detail},
    }


def build(args):
    """Bind the ledger and match omitted controls to the anchor frame."""
    payload, binding = read_bound(args.ledger, args.ledger_sha256)
    anchors, controls, reserved_patients = parse_ledger(payload)
    pairs, eligible_controls, rejections = match_pairs(anchors, controls)
    summary = summarize(anchors, controls, pairs, eligible_controls, rejections)
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "omitted workflow ALT2 control matching to the frozen anchor frame",
        "study": "exploratory matching audit; no training authorization, no label "
                 "mutation, no independent truth claim, no minimum-cost optimum claim",
        "inputs": {"ledger": binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "primary_train_chromosomes": list(TRAIN_CHROMOSOMES),
            "depth_bands": {name: BAND_LABELS[name] for name in BANDS},
            "exact_tumor_alt": EXACT_SUPPORT,
            "minimum_tumor_templates": MINIMUM_TEMPLATES,
            "minimum_usable_tumor_depth": MINIMUM_TUMOR_DEPTH,
            "minimum_normal_depth": MINIMUM_NORMAL_DEPTH,
            "ds_filter": DS_REFCALL,
            "workflow_filter": WORKFLOW_NOCONSENSUS,
            "anchor_eligibility": "measured strict eligibility required for every anchor",
            "control_eligibility": "exact DS RefCall, workflow NoConsensus, absent approval, "
                                    "no known competing evidence, tumor ALT exactly two, at "
                                    "least two distinct ALT templates, usable tumor depth at "
                                    "least two, normal depth at least 20 and normal ALT zero",
            "missing_evidence": "ineligible",
            "zero_measurement": "a paired integer depth of zero with an ALT count of zero "
                                "is measured evidence and stays ineligible",
            "malformed_filters": "empty or nonstring workflow and DS filters are rejected",
            "matching": "one to one within exact alias, chromosome and tumor depth band; "
                        "each group is complete bipartite so a sorted greedy assignment "
                        "maximizes cardinality without graph search",
            "tie_breaking": "sorted anchor key, then smallest absolute depth gap, then "
                            "sorted control key",
            "existing_matched_pairs": "outside the frame",
        },
        "provenance": {
            "labels_preserved": True,
            "official_hold_preserved": True,
            "reserved_patients_excluded": sorted(reserved_patients),
            "existing_matched_pairs_outside_frame": True,
            "ledger_binding": binding,
            "shared_helper_sha256": digest(Path(cohort.__file__).read_bytes()),
        },
        "matches": pairs,
        "unmatched_anchors": summary["unmatched_anchors"],
        "eligible_unmatched_controls": summary["eligible_unmatched_controls"],
        "control_rejections": summary["control_rejections"],
        "aliases": summary["aliases"],
        "donors": summary["donors"],
        "totals": {
            "anchors": len(anchors),
            "controls": len(controls),
            "eligible_controls": len(eligible_controls),
            "rejected_controls": len(rejections),
            "aliases": len(summary["aliases"]),
            "donors": len(summary["donors"]),
            "matches": len(pairs),
            "unmatched_anchors": len(summary["unmatched_anchors"]),
            "eligible_unmatched_controls": len(summary["eligible_unmatched_controls"]),
        },
        "exploratory_only": True,
        "training_authorized": False,
        "label_mutated": False,
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("omitted control match output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".omitted-alt2-controls-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("omitted control match output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError) as error:
        parser.exit(2, f"omitted control match audit failed: {error}\n")


if __name__ == "__main__":
    main()
