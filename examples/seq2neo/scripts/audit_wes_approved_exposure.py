#!/usr/bin/env python3
"""Audit the approved-cache-only matched exposure schedule.

The audit binds one SHA-256 ledger that carries the frozen matched schedule
and the frozen checkpoint. The ledger is a JSON object:

    {"reference": "GRCh38",
     "checkpoint_sha256": "<64 hex characters>",
     "reserved_patients": ["<patient id>", ...],
     "steps": [ [ {"sample_id": ..., "patient_id": ...,
                   "label": "Somatic" | "Reference" | "Germline",
                   "control_key": ["chr2", 100, "A", "G"],
                   "treatment_key": ["chr2", 200, "C", "T"]}, ... ], ... ]}

The schedule is frozen: every step is a nonempty list of visit objects and
each visit holds one untreated control visit and one intervention treatment
visit of the same specimen and donor. Both arms share the checkpoint,
the positive keys, the batch order, the class counts, the donor visit
counts and the optimizer schedule; the only intervention replaces the
exact allele key of selected approved Reference visits.

Only Reference visits may change key. A replacement keeps the chromosome
of the replaced key, so the two arms stay comparable within one
chromosome. Unaffected slots are preserved. A repeated visit across
updates is allowed, because the schedule is frozen before scoring and
each update is audited on its own.

The ledger is rejected when it is not a GRCh38 ledger, when the checkpoint
digest is malformed, when a reserved donor appears, when a sample alias
maps to more than one donor, when an exact key is malformed or leaves the
primary train chromosomes chr2 to chr20, when one exact key appears twice
in the same arm of the same step, when the class of one sample allele
contradicts itself across arms, when a plan is empty, or when a plan
changes nothing.

The report publishes the bound ledger digest, the bound checkpoint digest,
the matched step, class, alias and donor visit counts, the per-alias and
per-donor visit counts of every step and of the whole schedule, the raw
replaced visit count, the distinct effective dose per arm and the affected
donors.

Dose accounting keeps three different quantities apart. The raw replaced
slot count counts every replaced visit, however the schedule repeats it.
The distinct effective dose counts sample-bound allele keys, that is
(sample alias, exact allele key) pairs, so one genomic key used by two
donors stays two effective keys and one donor reusing one key across steps
stays one effective key. The net dose is the set difference of the two
arms over sample-bound allele keys: a key present in one arm and absent
from the other is a net exposure of that arm. Because the aggregate net
exposure is computed over the whole schedule, two Reference visits that
swap order cancel and report no net dose. The audit authorizes no fit,
mutates no label and admits no negative.
"""

import argparse
import hashlib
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
unique_fields = cohort.unique_fields
parse_identity = cohort.parse_identity

SCHEMA = "wes_approved_exposure.v1"
REFERENCE = "GRCh38"
TRAIN_CHROMOSOMES = tuple(f"chr{index}" for index in range(2, 21))
LABELS = ("Somatic", "Reference", "Germline")
VISIT_FIELDS = ("sample_id", "patient_id", "label", "control_key", "treatment_key")
ARMS = ("control", "treatment")


def parse_key(raw_key, label):
    """Validate one exact four-element canonical SNV on a primary chromosome."""
    key = cohort.parse_key(raw_key, label)
    if key[0] not in TRAIN_CHROMOSOMES:
        raise ValueError(f"chromosome {key[0]} is not a primary train chromosome")
    return key


def parse_ledger(payload):
    """Parse the ledger into steps of visits, aliases and reserved donors."""
    document = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(document, dict):
        raise ValueError("expected a ledger object")
    if document.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")
    checkpoint = document.get("checkpoint_sha256")
    if not isinstance(checkpoint, str) or len(checkpoint) != 64:
        raise ValueError("expected a 64 character checkpoint_sha256")
    if any(character not in "0123456789abcdef" for character in checkpoint):
        raise ValueError("expected a hexadecimal checkpoint_sha256")
    reserved = document.get("reserved_patients")
    if not isinstance(reserved, list):
        raise ValueError("expected a reserved patient list")
    reserved_donors = {parse_identity(value, "reserved patient") for value in reserved}
    steps = document.get("steps")
    if not isinstance(steps, list) or not steps:
        raise ValueError("expected a nonempty step list")
    visits, alias_donors, allele_classes = [], {}, {}
    for index, step in enumerate(steps):
        if not isinstance(step, list) or not step:
            raise ValueError(f"expected a nonempty visit list for step {index}")
        for visit in step:
            if not isinstance(visit, dict):
                raise ValueError(f"expected visit objects for step {index}")
            missing = [field for field in VISIT_FIELDS if field not in visit]
            if missing:
                raise ValueError(f"missing visit fields for step {index}: {missing}")
            sample_id = parse_identity(visit.get("sample_id"), "sample")
            patient_id = parse_identity(visit.get("patient_id"), "patient")
            label = visit.get("label")
            if label not in LABELS:
                raise ValueError(f"expected a label in {LABELS} for step {index}")
            if patient_id in reserved_donors:
                raise ValueError(f"reserved donor identity {patient_id} appears in the ledger")
            if alias_donors.setdefault(sample_id, patient_id) != patient_id:
                raise ValueError(f"inconsistent alias mapping for {sample_id}")
            control_key = parse_key(visit.get("control_key"), f"step {index} control key")
            treatment_key = parse_key(visit.get("treatment_key"),
                                      f"step {index} treatment key")
            for key in (control_key, treatment_key):
                held = allele_classes.setdefault((sample_id, key), label)
                if held != label:
                    raise ValueError(f"contradictory class for {sample_id} at {key}: "
                                     f"{held} and {label}")
            if control_key != treatment_key:
                if label != "Reference":
                    raise ValueError(f"only Reference visits may change key at step {index}")
                if treatment_key[0] != control_key[0]:
                    raise ValueError(f"replacement key must stay on chromosome "
                                     f"{control_key[0]} for step {index}")
            visits.append({"step": index, "sample_id": sample_id,
                           "patient_id": patient_id, "label": label,
                           "control_key": control_key, "treatment_key": treatment_key})
    if not any(visit["control_key"] != visit["treatment_key"] for visit in visits):
        raise ValueError("expected a plan with at least one replaced visit")
    return document, checkpoint, reserved_donors, visits


def check_arm_uniqueness(visits):
    """Reject an exact key that appears twice in the same arm of one step."""
    seen = {arm: {} for arm in ARMS}
    for visit in visits:
        for arm in ARMS:
            key = visit[f"{arm}_key"]
            bucket = seen[arm].setdefault(visit["step"], {})
            if key in bucket:
                raise ValueError(f"duplicate exact key {key} in the {arm} arm of "
                                 f"step {visit['step']}")
            bucket[key] = visit["sample_id"]


def key_list(key):
    """Return one exact canonical SNV as a JSON list."""
    return list(key)


def allele_list(alleles):
    """Return sample-bound allele keys as sorted JSON objects."""
    return [{"sample_id": sample_id, "key": key_list(key)}
            for sample_id, key in sorted(alleles)]


def visit_counts(visits, field):
    """Return the visit count of every alias or donor of one scope."""
    counts = {}
    for visit in visits:
        counts[visit[field]] = counts.get(visit[field], 0) + 1
    return dict(sorted(counts.items()))


def summarize_scope(visits):
    """Summarize one batch or the whole schedule."""
    classes = {name: 0 for name in LABELS}
    alias_counts = visit_counts(visits, "sample_id")
    donor_counts = visit_counts(visits, "patient_id")
    changed_control, changed_treatment = set(), set()
    control_alleles, treatment_alleles = set(), set()
    affected_donors = set()
    replaced = 0
    for visit in visits:
        classes[visit["label"]] += 1
        control = (visit["sample_id"], visit["control_key"])
        treatment = (visit["sample_id"], visit["treatment_key"])
        control_alleles.add(control)
        treatment_alleles.add(treatment)
        if control != treatment:
            replaced += 1
            changed_control.add(control)
            changed_treatment.add(treatment)
            affected_donors.add(visit["patient_id"])
    net_control = control_alleles - treatment_alleles
    net_treatment = treatment_alleles - control_alleles
    return {
        "visits": len(visits),
        "classes": classes,
        "aliases": len(alias_counts),
        "alias_ids": list(alias_counts),
        "alias_visit_counts": alias_counts,
        "donors": len(donor_counts),
        "donor_ids": list(donor_counts),
        "donor_visit_counts": donor_counts,
        "replaced_visits": replaced,
        "unaffected_visits": len(visits) - replaced,
        "distinct_changed_control_keys": len(changed_control),
        "distinct_changed_treatment_keys": len(changed_treatment),
        "changed_control_alleles": allele_list(changed_control),
        "changed_treatment_alleles": allele_list(changed_treatment),
        "changed_control_keys": sorted({key for _, key in changed_control}),
        "changed_treatment_keys": sorted({key for _, key in changed_treatment}),
        "net_dose": {"control_arm": len(net_control),
                     "treatment_arm": len(net_treatment)},
        "affected_donors": sorted(affected_donors),
        "affected_donor_count": len(affected_donors),
    }


def summarize(visits):
    """Summarize every step and the whole matched schedule."""
    by_step = {}
    for visit in visits:
        by_step.setdefault(visit["step"], []).append(visit)
    steps = [{"step": index, **summarize_scope(by_step[index])}
             for index in sorted(by_step)]
    totals = summarize_scope(visits)
    detail = {field: totals.pop(field) for field in (
        "changed_control_alleles", "changed_treatment_alleles",
        "changed_control_keys", "changed_treatment_keys", "affected_donors",
    )}
    detail["alias_donors"] = dict(sorted(
        (visit["sample_id"], visit["patient_id"]) for visit in visits
    ))
    totals.update(
        steps=len(steps),
        affected_donors=totals.pop("affected_donor_count"),
        distinct_effective_dose={
            "control_arm": totals["distinct_changed_control_keys"],
            "treatment_arm": totals["distinct_changed_treatment_keys"],
        },
        distinct_net_exposure=totals.pop("net_dose"),
    )
    totals.pop("alias_ids")
    totals.pop("donor_ids")
    return steps, totals, detail


def build(args):
    """Bind the ledger and audit the matched schedule."""
    payload, binding = read_bound(args.ledger, args.ledger_sha256)
    document, checkpoint, reserved_donors, visits = parse_ledger(payload)
    check_arm_uniqueness(visits)
    steps, totals, detail = summarize(visits)
    canonical = json.dumps(document, sort_keys=True, separators=(",", ":"),
                           ensure_ascii=False, allow_nan=False).encode("utf-8")
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "approved-cache-only matched exposure schedule audit",
        "study": "frozen matched schedule audit; no fit is performed, no label is "
                 "mutated, no negative is admitted",
        "inputs": {"ledger": binding},
        "ledger_canonical_sha256": digest(canonical),
        "checkpoint": {"checkpoint_sha256": checkpoint},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes()),
                           "helper_sha256": digest(Path(cohort.__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "labels": list(LABELS),
            "train_chromosomes": list(TRAIN_CHROMOSOMES),
            "replacement_rule": "only Reference visits may change key",
            "replacement_chromosome_rule": "a replacement stays on the chromosome "
                                            "of the replaced key",
            "unaffected_slots": "preserved",
            "repeated_visits": "a visit may repeat across steps",
            "arm_key_uniqueness": "exact keys are unique within one arm of one step",
            "dose_accounting": "the raw replaced slot count, the distinct effective "
                               "dose over sample-bound allele keys and the net dose "
                               "over the arm set differences are reported apart",
            "effective_dose_unit": "(sample alias, exact allele key)",
            "net_dose_rule": "a key present in one arm and absent from the other arm "
                             "is a net exposure of that arm",
            "alias_rule": "one sample alias maps to exactly one donor",
            "class_rule": "one sample allele carries one class across arms",
            "reserved_patients": sorted(reserved_donors),
            "unit_of_support": "biological patient",
            "extra_fields_ignored": True,
        },
        "steps": steps,
        "totals": totals,
        "aliases": detail["alias_donors"],
        "changed_control_keys": detail["changed_control_keys"],
        "changed_treatment_keys": detail["changed_treatment_keys"],
        "changed_control_alleles": detail["changed_control_alleles"],
        "changed_treatment_alleles": detail["changed_treatment_alleles"],
        "affected_donors": detail["affected_donors"],
        "exploratory_only": True,
        "training_authorized": False,
        "label_mutated": False,
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("approved exposure output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".approved-exposure-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("approved exposure output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for option in ("ledger", "outdir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        parser.exit(2, f"approved exposure audit failed: {error}\n")


if __name__ == "__main__":
    main()
