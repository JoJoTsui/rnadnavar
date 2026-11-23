#!/usr/bin/env python3
"""Reconcile cohort ALT2 workflow-positive evidence against exact observations.

The audit binds a GRCh38 frame and observation packet by SHA-256. Each frame
row is one approved train-pool workflow-positive SNV lead, identified by its
sample alias, its biological patient and its exact allele key. A list of
reserved patient identities is bound with the frame and any overlap is
rejected, so a reserved patient contributes no row and no denominator.

Every frame row is a workflow Somatic lead by contract. The observation
packet supplies the native counts for exactly those sample-allele keys:
overlap- and BAQ-adjusted tumor depth and ALT counts, stored BQ20/MQ20
proper-pair distinct RG/QNAME ALT templates, and the equivalent normal
depth and ALT counts. Depth and ALT are jointly null when the source is
unavailable; such a source stays identifiable as unavailable and supplies
no zero evidence. Templates are a nonnegative integer or null and are
filtered differently from the corrected read counts.

Each row receives exactly one exclusive state, in order: tumor_unavailable,
other_corrected_support, tumor_templates_unresolved, normal_unavailable,
normal_alt_observed, shallow_normal_zero and covered_normal_zero. The
report publishes per-state sample-allele and patient denominators, the
per-patient state counts and the exact per-row states. Exact covered-normal-
zero leads are reported for subsequent review with their workflow
provenance. The audit authorizes no training and mutates no label.
"""

import argparse
import hashlib
import json
import os
import platform
import tempfile
from pathlib import Path

SCHEMA = "wes_alt2_cohort_low_support.v1"
REFERENCE = "GRCh38"
WORKFLOW_FILTER = "Somatic"
STATES = ("tumor_unavailable", "other_corrected_support",
          "tumor_templates_unresolved", "normal_unavailable",
          "normal_alt_observed", "shallow_normal_zero", "covered_normal_zero")
MEASUREMENTS = ("tumor_depth", "tumor_alt", "tumor_alt_templates",
                "normal_depth", "normal_alt")
COUNT_PAIRS = (("tumor_depth", "tumor_alt"), ("normal_depth", "normal_alt"))
EXACT_SUPPORT = 2
MINIMUM_TEMPLATES = 2
SHALLOW_NORMAL_DEPTH = 20
BASES = ("A", "C", "G", "T")


def digest(payload):
    """Return the SHA-256 hex digest of one byte payload."""
    return hashlib.sha256(payload).hexdigest()


def read_bound(path, expected):
    """Read one bound input and verify its declared SHA-256."""
    payload = Path(path).read_bytes()
    sha256 = digest(payload)
    if sha256 != expected:
        raise ValueError(f"checksum mismatch for {path}")
    return payload, {"path": str(path), "size": len(payload), "sha256": sha256}


def unique_fields(pairs):
    """Reject a repeated JSON field name."""
    result = {}
    for name, value in pairs:
        if name in result:
            raise ValueError(f"duplicate JSON field {name!r}")
        result[name] = value
    return result


def parse_key(raw_key, label):
    """Validate one exact four-element allele key."""
    if not isinstance(raw_key, list) or len(raw_key) != 4:
        raise ValueError(f"expected a four-element allele key for {label}")
    chrom, position, ref, alt = raw_key
    if not isinstance(chrom, str) or not chrom:
        raise ValueError(f"invalid canonical SNV {raw_key}")
    if type(position) is not int or position < 1:
        raise ValueError(f"invalid canonical SNV {raw_key}")
    if ref not in BASES or alt not in BASES or ref == alt:
        raise ValueError(f"invalid canonical SNV {raw_key}")
    return (chrom, position, ref, alt)


def parse_identity(value, label):
    """Validate one sample or patient identity."""
    if not isinstance(value, str) or not value:
        raise ValueError(f"expected a nonempty {label} identity")
    return value


def parse_frame(payload):
    """Parse the frame into frame rows and reserved patient identities."""
    frame = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(frame, dict):
        raise ValueError("expected a frame object")
    if frame.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} frame")
    reserved = frame.get("reserved_patients")
    if not isinstance(reserved, list):
        raise ValueError("expected a reserved patient list")
    reserved_patients = {parse_identity(value, "reserved patient") for value in reserved}
    rows = frame.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty frame row list")
    records, patients = [], {}
    seen = set()
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected frame row objects")
        sample_id = parse_identity(row.get("sample_id"), "sample")
        patient_id = parse_identity(row.get("patient_id"), "patient")
        key = parse_key(row.get("key"), "frame")
        if patient_id in reserved_patients:
            raise ValueError(f"reserved patient identity {patient_id} appears in the frame")
        if patients.setdefault(sample_id, patient_id) != patient_id:
            raise ValueError(f"inconsistent sample identity for {sample_id}")
        if (sample_id, key) in seen:
            raise ValueError(f"duplicate sample-allele key for {sample_id} at {key}")
        seen.add((sample_id, key))
        records.append({"sample_id": sample_id, "patient_id": patient_id, "key": key})
    return records, reserved_patients


def parse_counts(depth, alt, label, key):
    """Validate one jointly null or complete depth and ALT count pair."""
    if depth is None or alt is None:
        if depth is not None or alt is not None:
            raise ValueError(f"expected {label}_depth and {label}_alt to be jointly null "
                             f"for {key}")
        return None, None
    if type(depth) is not int or depth < 1:
        raise ValueError(f"expected a positive integer {label}_depth for {key}")
    if type(alt) is not int or alt < 0:
        raise ValueError(f"expected a nonnegative integer {label}_alt for {key}")
    if alt > depth:
        raise ValueError(f"expected {label}_alt at most {label}_depth for {key}")
    return depth, alt


def parse_observations(payload, frame):
    """Parse the observation packet into keyed per sample-allele records."""
    document = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(document, dict):
        raise ValueError("expected an observation object")
    if document.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} observation table")
    rows = document.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty observation row list")
    expected = {(entry["sample_id"], entry["key"]) for entry in frame}
    records = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected observation row objects")
        sample_id = parse_identity(row.get("sample_id"), "sample")
        key = parse_key(row.get("key"), "observation")
        if (sample_id, key) in records:
            raise ValueError(f"duplicate observation for {sample_id} at {key}")
        if (sample_id, key) not in expected:
            raise ValueError(f"extra observation for {sample_id} at {key} outside the frame")
        missing = [field for field in MEASUREMENTS if field not in row]
        if missing:
            raise ValueError(f"missing measurement fields for {sample_id} at {key}: {missing}")
        counts = {}
        for depth_field, alt_field in COUNT_PAIRS:
            depth, alt = parse_counts(row.get(depth_field), row.get(alt_field),
                                      depth_field[:-6], key)
            counts[depth_field] = depth
            counts[alt_field] = alt
        templates = row.get("tumor_alt_templates")
        if templates is not None and (type(templates) is not int or templates < 0):
            raise ValueError(f"expected a nonnegative integer tumor_alt_templates for {key}")
        counts["tumor_alt_templates"] = templates
        records[(sample_id, key)] = counts
    for sample_id, key in sorted(expected):
        if (sample_id, key) not in records:
            raise ValueError(f"missing observation for {sample_id} at {key}")
    return records


def classify(counts):
    """Classify one observed sample-allele into exactly one exclusive state."""
    if counts["tumor_depth"] is None:
        return "tumor_unavailable"
    if counts["tumor_alt"] != EXACT_SUPPORT:
        return "other_corrected_support"
    templates = counts["tumor_alt_templates"]
    if templates is None or templates < MINIMUM_TEMPLATES:
        return "tumor_templates_unresolved"
    if counts["normal_depth"] is None:
        return "normal_unavailable"
    if counts["normal_alt"] > 0:
        return "normal_alt_observed"
    if counts["normal_depth"] < SHALLOW_NORMAL_DEPTH:
        return "shallow_normal_zero"
    return "covered_normal_zero"


def summarize(records):
    """Summarize rows, per-state denominators and per-patient state counts."""
    rows, patients = [], {}
    for entry in records:
        counts = entry["counts"]
        state = classify(counts)
        row = {"sample_id": entry["sample_id"], "patient_id": entry["patient_id"],
               "key": list(entry["key"]), "state": state,
               "workflow_filter": WORKFLOW_FILTER,
               **{field: counts[field] for field in MEASUREMENTS},
               "counts": {field: counts[field] for field in MEASUREMENTS}}
        rows.append(row)
        states = patients.setdefault(entry["patient_id"],
                                     {name: 0 for name in STATES})
        states[state] += 1
    states = {name: {"rows": 0, "patients": 0} for name in STATES}
    for row in rows:
        states[row["state"]]["rows"] += 1
    for counts in patients.values():
        for name in STATES:
            if counts[name]:
                states[name]["patients"] += 1
    return rows, states, patients


def build(args):
    """Bind both inputs and reconcile the cohort evidence."""
    frame_payload, frame_binding = read_bound(args.frame, args.frame_sha256)
    observation_payload, observation_binding = read_bound(args.observations,
                                                          args.observations_sha256)
    frame, reserved_patients = parse_frame(frame_payload)
    records = parse_observations(observation_payload, frame)
    reconciled = []
    for entry in frame:
        key = (entry["sample_id"], entry["key"])
        reconciled.append({**entry, "counts": records[key]})
    rows, states, patients = summarize(reconciled)
    leads = [{**row, "workflow_provenance": {"workflow_filter": WORKFLOW_FILTER,
                                              "lead_contract": "workflow Somatic lead"}}
             for row in rows if row["state"] == "covered_normal_zero"]
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "cohort low-support workflow-positive exact native evidence",
        "study": "descriptive recount for eligibility measurement; no training "
                 "authorization, no label mutation, no independent truth claim",
        "inputs": {"frame": frame_binding, "observations": observation_binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "states": list(STATES),
            "state_order": "exclusive and evaluated in the listed order",
            "workflow_filter": WORKFLOW_FILTER,
            "exact_tumor_support": EXACT_SUPPORT,
            "minimum_tumor_templates": MINIMUM_TEMPLATES,
            "shallow_normal_depth": SHALLOW_NORMAL_DEPTH,
            "unavailable_rule": "jointly null depth and ALT stay unavailable and "
                                "supply no zero evidence",
            "reserved_patients": sorted(reserved_patients),
            "unit_of_eligibility": "biological patient",
            "extra_fields_ignored": True,
        },
        "rows": rows,
        "states": states,
        "patients": patients,
        "totals": {"rows": len(rows),
                   "patients": len(patients),
                   "samples": len({row["sample_id"] for row in rows})},
        "review": {"covered_normal_zero_leads": leads,
                   "training_authorized": False,
                   "label_mutated": False},
        "training_authorized": False,
        "label_mutated": False,
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("cohort low-support output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".cohort-low-support-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("cohort low-support output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for option in ("frame", "observations", "outdir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    for option in ("frame-sha256", "observations-sha256"):
        parser.add_argument(f"--{option}", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        parser.exit(2, f"cohort low-support audit failed: {error}\n")


if __name__ == "__main__":
    main()
