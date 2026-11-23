#!/usr/bin/env python3
"""Screen the omitted hard controls at the frozen operating point.

The audit binds one SHA-256 ledger that carries the frozen operating point
and every omitted control row of the measured frame. The ledger is a JSON
object:

    {"reference": "GRCh38",
     "checkpoint_sha256": "<64 hex characters>",
     "reserved_patients": ["<patient id>", ...],
     "rows": [{"sample_id": ..., "patient_id": ...,
               "key": ["chr2", 100, "A", "G"],
               "stage": "not_nominated" | "not_prepared" | "scored",
               "tumor_alt": 2 | null,
               "normal_depth": 30 | null,
               "normal_alt": 0 | null,
               "prediction": "Reference" | "Germline" | "Somatic" | null}, ...]}

The frame comprises only the count-eligible omissions of ticket 26 on the
primary train chromosomes chr2 to chr20. Every row keeps its own stage, so
a row that never reached the frozen model is never silently dropped: a
not-nominated row and a not-prepared row each keep their failure stage.

Reserved patient identities are bound with the ledger and are rejected
outright, so a reserved donor contributes no row and no denominator. A
sample alias maps to exactly one patient, and an exact sample allele may
appear only once. Counts are integers: a boolean is not a count. The normal
depth and ALT count are either both null or both nonnegative integers, the
normal ALT count may not exceed the depth, and a depth of zero with an ALT
count of zero is a measured shallow normal rather than an unavailable
normal. A non-scored row carries all three measurements and a null
prediction. A scored row carries a nonnegative tumor ALT count and one
supported prediction.

The screening attrition is sequential and complete. Nomination and
preparation failures are reported separately. Among scored rows the normal
evidence is checked first, and an unavailable normal, a low normal and an
observed normal ALT count are reported as separate losses. The class totals
of the scored rows are reported conditional on that eligibility. A scored
Somatic row with a tumor ALT count of exactly two, a normal ALT count of
zero and a normal depth of at least twenty enters the review queue
`review_candidates` as an exact review key. Every other scored row is a
measured negative screening outcome.

The report publishes the bound input hash, the bound checkpoint digest, the
exact per-row outcomes, the deterministic review queue and the full
attrition. The audit is exploratory only: it publishes no label, admits no
negative and authorizes no training.
"""

import argparse
import hashlib
import json
import os
import platform
import tempfile
from pathlib import Path

SCHEMA = "wes_alt2_omitted_hard_controls.v1"
REFERENCE = "GRCh38"
TRAIN_CHROMOSOMES = tuple(f"chr{index}" for index in range(2, 21))
STAGES = ("not_nominated", "not_prepared", "scored")
PREDICTIONS = ("Reference", "Germline", "Somatic")
BASES = ("A", "C", "G", "T")
EXACT_TUMOR_ALT = 2
MINIMUM_NORMAL_DEPTH = 20
ROW_FIELDS = ("sample_id", "patient_id", "key", "stage", "tumor_alt",
              "normal_depth", "normal_alt", "prediction")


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


def parse_identity(value, label):
    """Validate one sample or patient identity."""
    if not isinstance(value, str) or not value:
        raise ValueError(f"expected a nonempty {label} identity")
    return value


def parse_key(raw_key):
    """Validate one exact four-element allele key on a primary chromosome."""
    if not isinstance(raw_key, list) or len(raw_key) != 4:
        raise ValueError(f"expected a four-element allele key, got {raw_key!r}")
    chrom, position, ref, alt = raw_key
    if not isinstance(chrom, str) or not chrom:
        raise ValueError(f"invalid canonical SNV {raw_key!r}")
    if type(position) is not int or position < 1:
        raise ValueError(f"invalid canonical SNV {raw_key!r}")
    if ref not in BASES or alt not in BASES or ref == alt:
        raise ValueError(f"invalid canonical SNV {raw_key!r}")
    if chrom not in TRAIN_CHROMOSOMES:
        raise ValueError(f"chromosome {chrom} is not a primary train chromosome")
    return (chrom, position, ref, alt)


def parse_count(value, label, key, *, required=False):
    """Validate one optional or required nonnegative integer count."""
    if value is None:
        if required:
            raise ValueError(f"expected a nonnegative integer {label} for {key}")
        return None
    if type(value) is not int or value < 0:
        raise ValueError(f"expected a nonnegative integer {label} for {key}")
    return value


def review_key(key):
    """Return the exact review key of one allele key."""
    chrom, position, ref, alt = key
    return f"{chrom}:{position} {ref}>{alt}"


def parse_ledger(payload):
    """Parse the ledger into frame rows and reserved patient identities."""
    ledger = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(ledger, dict):
        raise ValueError("expected a ledger object")
    if ledger.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")
    checkpoint = ledger.get("checkpoint_sha256")
    if not isinstance(checkpoint, str) or len(checkpoint) != 64:
        raise ValueError("expected a 64 character checkpoint_sha256")
    if any(character not in "0123456789abcdef" for character in checkpoint):
        raise ValueError("expected a hexadecimal checkpoint_sha256")
    reserved = ledger.get("reserved_patients")
    if not isinstance(reserved, list):
        raise ValueError("expected a reserved patient list")
    reserved_patients = {parse_identity(value, "reserved patient") for value in reserved}

    rows_raw = ledger.get("rows")
    if not isinstance(rows_raw, list):
        raise ValueError("expected a row list")
    records, aliases, seen = [], {}, set()
    for raw in rows_raw:
        if not isinstance(raw, dict):
            raise ValueError("expected ledger row objects")
        missing = [field for field in ROW_FIELDS if field not in raw]
        if missing:
            raise ValueError(f"missing field(s) {missing} in ledger row")
        sample_id = parse_identity(raw["sample_id"], "sample")
        patient_id = parse_identity(raw["patient_id"], "patient")
        key = parse_key(raw["key"])
        if patient_id in reserved_patients:
            raise ValueError(f"reserved patient identity {patient_id} appears in the ledger")
        if aliases.setdefault(sample_id, patient_id) != patient_id:
            raise ValueError(f"inconsistent patient alias for sample {sample_id}")
        if (sample_id, key) in seen:
            raise ValueError(f"duplicate sample-allele key for {sample_id} at {list(key)}")
        seen.add((sample_id, key))

        stage = raw["stage"]
        if stage not in STAGES:
            raise ValueError(f"expected a stage in {list(STAGES)} for {sample_id} at "
                             f"{list(key)}")
        prediction = raw["prediction"]
        if prediction is not None and prediction not in PREDICTIONS:
            raise ValueError(f"expected a prediction in {list(PREDICTIONS)} or null for "
                             f"{sample_id} at {list(key)}")
        scored = stage == "scored"
        if scored and prediction is None:
            raise ValueError(f"expected a supported prediction for the scored row "
                             f"{sample_id} at {list(key)}")
        if not scored and prediction is not None:
            raise ValueError(f"expected a null prediction for the {stage} row "
                             f"{sample_id} at {list(key)}")

        tumor_alt = parse_count(raw["tumor_alt"], "tumor_alt", list(key), required=scored)
        normal_depth = parse_count(raw["normal_depth"], "normal_depth", list(key))
        normal_alt = parse_count(raw["normal_alt"], "normal_alt", list(key))
        if (normal_depth is None) != (normal_alt is None):
            raise ValueError(f"expected normal_depth and normal_alt to be jointly null "
                             f"for {sample_id} at {list(key)}")
        if normal_depth is not None and normal_alt > normal_depth:
            raise ValueError(f"expected normal_alt at most normal_depth for {sample_id} "
                             f"at {list(key)}")
        records.append({"sample_id": sample_id, "patient_id": patient_id, "key": key,
                        "stage": stage, "tumor_alt": tumor_alt,
                        "normal_depth": normal_depth, "normal_alt": normal_alt,
                        "prediction": prediction})
    return records, reserved_patients, checkpoint


def screen_row(record):
    """Return the screening outcome of one frame row."""
    if record["stage"] == "not_nominated":
        return "nomination_failure"
    if record["stage"] == "not_prepared":
        return "preparation_failure"
    if record["normal_depth"] is None:
        return "normal_unavailable"
    if record["normal_depth"] < MINIMUM_NORMAL_DEPTH:
        return "low_normal"
    if record["normal_alt"] != 0:
        return "normal_alt_observed"
    if record["prediction"] == "Somatic":
        if record["tumor_alt"] == EXACT_TUMOR_ALT:
            return "review_candidate"
        return "somatic_excluded_by_tumor_alt"
    return "measured_negative"


def summarize(records):
    """Summarize the sequential attrition, the class totals and the queue."""
    nomination_failed = sum(1 for record in records if record["stage"] == "not_nominated")
    nomination_passed = len(records) - nomination_failed
    preparation_failed = sum(1 for record in records if record["stage"] == "not_prepared")
    preparation_passed = nomination_passed - preparation_failed
    scored = [record for record in records if record["stage"] == "scored"]

    unavailable = sum(1 for record in scored if record["normal_depth"] is None)
    low = sum(1 for record in scored
              if record["normal_depth"] is not None
              and record["normal_depth"] < MINIMUM_NORMAL_DEPTH)
    alt_observed = sum(1 for record in scored
                       if record["normal_depth"] is not None
                       and record["normal_depth"] >= MINIMUM_NORMAL_DEPTH
                       and record["normal_alt"] != 0)
    eligible = [record for record in scored
                if record["normal_depth"] is not None
                and record["normal_depth"] >= MINIMUM_NORMAL_DEPTH
                and record["normal_alt"] == 0]
    ineligible = [record for record in scored if record not in eligible]

    def class_totals(rows):
        totals = {name: 0 for name in PREDICTIONS}
        for record in rows:
            totals[record["prediction"]] += 1
        return totals

    outcomes, candidates = [], []
    for record in sorted(records, key=lambda item: (item["sample_id"], item["key"])):
        outcome = screen_row(record)
        outcomes.append({
            "sample_id": record["sample_id"],
            "patient_id": record["patient_id"],
            "key": list(record["key"]),
            "review_key": review_key(record["key"]),
            "stage": record["stage"],
            "prediction": record["prediction"],
            "tumor_alt": record["tumor_alt"],
            "normal_depth": record["normal_depth"],
            "normal_alt": record["normal_alt"],
            "outcome": outcome,
        })
        if outcome == "review_candidate":
            candidates.append({
                "sample_id": record["sample_id"],
                "patient_id": record["patient_id"],
                "key": list(record["key"]),
                "review_key": review_key(record["key"]),
                "prediction": record["prediction"],
                "tumor_alt": record["tumor_alt"],
                "normal_depth": record["normal_depth"],
                "normal_alt": record["normal_alt"],
            })
    candidates.sort(key=lambda item: (item["sample_id"], item["key"]))

    measured_negatives = sum(1 for item in outcomes if item["outcome"] == "measured_negative")
    excluded_by_tumor_alt = sum(1 for item in outcomes
                                if item["outcome"] == "somatic_excluded_by_tumor_alt")

    attrition = {
        "total_rows": len(records),
        "nomination": {"failed": nomination_failed, "passed": nomination_passed},
        "preparation": {"failed": preparation_failed, "passed": preparation_passed},
        "scored_rows": len(scored),
        "normal_evidence": {
            "unavailable": unavailable,
            "low": low,
            "alt_observed": alt_observed,
            "eligible": len(eligible),
        },
        "eligible_scored_rows": len(eligible),
        "class_totals": {"eligible": class_totals(eligible),
                         "ineligible": class_totals(ineligible)},
        "measured_negatives": measured_negatives,
        "somatic_excluded_by_tumor_alt": excluded_by_tumor_alt,
        "review_candidates": len(candidates),
        "steps": [
            {"step": "nomination", "input": len(records),
             "failed": nomination_failed, "passed": nomination_passed},
            {"step": "preparation", "input": nomination_passed,
             "failed": preparation_failed, "passed": preparation_passed},
            {"step": "scoring", "input": preparation_passed, "passed": len(scored)},
            {"step": "normal_evidence", "input": len(scored),
             "failed": unavailable + low + alt_observed, "passed": len(eligible)},
            {"step": "class_screening", "input": len(eligible),
             "review_candidates": len(candidates),
             "measured_negatives": measured_negatives},
        ],
    }
    return attrition, candidates, outcomes


def summarize_aliases(records, outcomes):
    """Summarize the row, stage and candidate counts per alias and per donor."""
    aliases, donors = {}, {}
    for record in records:
        alias = aliases.setdefault(record["sample_id"], {
            "patient_ids": set(), "rows": 0, "scored": 0, "review_candidates": 0})
        alias["patient_ids"].add(record["patient_id"])
        alias["rows"] += 1
        if record["stage"] == "scored":
            alias["scored"] += 1
        donor = donors.setdefault(record["patient_id"], {
            "aliases": set(), "rows": 0, "scored": 0, "review_candidates": 0})
        donor["aliases"].add(record["sample_id"])
        donor["rows"] += 1
        if record["stage"] == "scored":
            donor["scored"] += 1
    for item in outcomes:
        if item["outcome"] == "review_candidate":
            aliases[item["sample_id"]]["review_candidates"] += 1
            donors[item["patient_id"]]["review_candidates"] += 1
    alias_counts = {
        name: {"patient_ids": sorted(value["patient_ids"]), "rows": value["rows"],
               "scored": value["scored"], "review_candidates": value["review_candidates"]}
        for name, value in sorted(aliases.items())}
    donor_counts = {
        name: {"aliases": sorted(value["aliases"]), "rows": value["rows"],
               "scored": value["scored"], "review_candidates": value["review_candidates"]}
        for name, value in sorted(donors.items())}
    return alias_counts, donor_counts


def build(args):
    """Bind the ledger and screen the omitted hard controls."""
    payload, binding = read_bound(args.ledger, args.ledger_sha256)
    records, reserved_patients, checkpoint = parse_ledger(payload)
    attrition, candidates, outcomes = summarize(records)
    aliases, donors = summarize_aliases(records, outcomes)
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "omitted hard control screening at the frozen operating point",
        "study": "exploratory screening audit; no training authorization, no label "
                 "mutation, no negative admission, no independent truth claim",
        "inputs": {"ledger": binding},
        "checkpoint": {"checkpoint_sha256": checkpoint},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "primary_train_chromosomes": list(TRAIN_CHROMOSOMES),
            "stages": list(STAGES),
            "predictions": list(PREDICTIONS),
            "exact_tumor_alt": EXACT_TUMOR_ALT,
            "minimum_normal_depth": MINIMUM_NORMAL_DEPTH,
            "review_rule": "scored Somatic with tumor ALT exactly two, normal ALT zero "
                           "and normal depth at least twenty",
            "missing_evidence": "an unavailable normal is a measured loss, not a negative",
            "zero_normal": "a depth of zero with an ALT count of zero is a measured "
                           "shallow normal and stays ineligible",
            "non_somatic_scored_row": "a measured negative screening outcome",
            "negative_admission": "outside this CLI; affirmative evidence and a qualified "
                                  "supplement are required",
        },
        "provenance": {
            "labels_preserved": True,
            "reserved_patients_excluded": sorted(reserved_patients),
            "ledger_binding": binding,
            "checkpoint_binding": {"checkpoint_sha256": checkpoint},
        },
        "review_candidates": candidates,
        "attrition": attrition,
        "aliases": aliases,
        "donors": donors,
        "row_outcomes": outcomes,
        "totals": {
            "rows": len(records),
            "scored": attrition["scored_rows"],
            "eligible_scored": attrition["eligible_scored_rows"],
            "measured_negatives": attrition["measured_negatives"],
            "review_candidates": len(candidates),
            "aliases": len(aliases),
            "donors": len(donors),
        },
        "exploratory_only": True,
        "training_authorized": False,
        "label_mutated": False,
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("omitted hard control output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".omitted-hard-controls-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("omitted hard control output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError) as error:
        parser.exit(2, f"omitted hard control screening failed: {error}\n")


if __name__ == "__main__":
    main()
