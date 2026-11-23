#!/usr/bin/env python3
"""Match model-visible weak Somatic controls for the six hard omissions.

Optimizing precision at preserved recall needs positives at the same
model-visible support as the proposed negative examples. The hard omissions
all carry a model-visible tumor ALT of two, so the audit matches each
omission to an eligible cached control observed at the same support.

The audit binds one SHA-256 ledger in GRCh38 that carries the reserved donor
identities, the omission targets and the cached control pool. Every target
and control row carries exactly the fields sample_id, donor, key, tumor_depth,
tumor_alt, normal_depth and normal_alt. The key is a canonical chr2 to chr20
SNV tuple. All counts are nonnegative integers and an ALT count never exceeds
its depth. Reserved donors are rejected outright, an exact specimen allele may
appear only once within or across the two arms, and a sample alias maps to
exactly one donor.

A row is experimentally eligible when the model-visible support matches the
weak control support: tumor ALT exactly two, a tumor depth in the 20 to 29 or
the 30 to 39 band, a covered model normal with ALT zero, and a normal depth
in the 20 to 39 band or at least 40. Structurally valid but experimentally
ineligible rows are kept and counted, never dropped.

Two views are reported independently. The exact view additionally requires the
identical aliquot and the identical chromosome. The secondary view collapses
the chromosome inside the same aliquot while retaining both depth bands. A
matched positive is used at most once per view. Within each common stratum
the targets and the controls are sorted by exact key and paired in order
until one side is exhausted. Class labels, ranks and matches never follow raw
model scores.

The report publishes the counts per view, the deterministic non-reused pairs,
the per-target eligibility, the available-control count and the match or
unmatched status, and the source and script hashes. The audit carries no
training authorization and admits no label.
"""

import argparse
import json
import os
import platform
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import audit_wes_alt2_cohort_low_support as cohort  # noqa: E402

digest = cohort.digest
read_bound = cohort.read_bound
unique_fields = cohort.unique_fields

SCHEMA = "wes_alt2_hard_control_matches.v1"
REFERENCE = "GRCh38"
TRAIN_CHROMOSOMES = tuple(f"chr{index}" for index in range(2, 21))
LEDGER_FIELDS = ("reference", "reserved_donors", "targets", "controls")
ROW_FIELDS = ("sample_id", "donor", "key", "tumor_depth", "tumor_alt",
              "normal_depth", "normal_alt")
ARMS = ("targets", "controls")
VIEWS = ("exact", "secondary")
EXACT_TUMOR_ALT = 2
TUMOR_BANDS = ("20_29", "30_39")
NORMAL_BANDS = ("20_39", "40_plus")
BAND_LABELS = {
    "20_29": "tumor depth 20 to 29",
    "30_39": "tumor depth 30 to 39",
    "20_39": "normal depth 20 to 39",
    "40_plus": "normal depth 40 or more",
}
INELIGIBLE_REASONS = {
    "tumor_alt_not_two": "the model-visible tumor ALT count is not exactly two",
    "tumor_depth_out_of_band": "the tumor depth is outside the 20 to 39 band",
    "normal_alt_not_zero": "the model normal ALT count is not zero",
    "normal_depth_below_20": "the normal depth is below twenty",
}


def parse_identity(value, role):
    """Validate an identity without allowing padded aliases across split gates."""
    if not isinstance(value, str) or not value or value != value.strip():
        raise ValueError(f"expected an unpadded nonempty {role} identity")
    return value


def parse_key(raw_key):
    """Validate one canonical chr2 to chr20 SNV allele key."""
    key = cohort.parse_key(raw_key, "hard control match")
    if key[0] not in TRAIN_CHROMOSOMES:
        raise ValueError(f"expected a canonical chr2 to chr20 SNV key, found {list(key)}")
    return key


def parse_count(value, label, key):
    """Validate one nonnegative integer count."""
    if type(value) is not int or value < 0:
        raise ValueError(f"expected a nonnegative integer {label} for {list(key)}")
    return value


def parse_row(raw, arm, reserved, aliases, seen):
    """Validate one target or control row against the arm contracts."""
    if not isinstance(raw, dict):
        raise ValueError(f"expected {arm} row objects")
    missing = [field for field in ROW_FIELDS if field not in raw]
    if missing:
        raise ValueError(f"missing field(s) {missing} in an {arm} row")
    undeclared = sorted(set(raw) - set(ROW_FIELDS))
    if undeclared:
        raise ValueError(f"undeclared field(s) {undeclared} in an {arm} row")
    sample_id = parse_identity(raw["sample_id"], "sample")
    donor = parse_identity(raw["donor"], "donor")
    key = parse_key(raw["key"])
    if donor in reserved:
        raise ValueError(f"reserved donor {donor} appears in the ledger")
    if aliases.setdefault(sample_id, donor) != donor:
        raise ValueError(f"inconsistent donor alias for sample {sample_id}")
    if (sample_id, key) in seen:
        raise ValueError(f"duplicate specimen allele for {sample_id} at {list(key)}")
    seen.add((sample_id, key))
    tumor_depth = parse_count(raw["tumor_depth"], "tumor_depth", key)
    tumor_alt = parse_count(raw["tumor_alt"], "tumor_alt", key)
    normal_depth = parse_count(raw["normal_depth"], "normal_depth", key)
    normal_alt = parse_count(raw["normal_alt"], "normal_alt", key)
    if tumor_alt > tumor_depth:
        raise ValueError(f"expected tumor_alt at most tumor_depth for {list(key)}")
    if normal_alt > normal_depth:
        raise ValueError(f"expected normal_alt at most normal_depth for {list(key)}")
    return {"sample_id": sample_id, "donor": donor, "key": key,
            "tumor_depth": tumor_depth, "tumor_alt": tumor_alt,
            "normal_depth": normal_depth, "normal_alt": normal_alt}


def parse_ledger(payload):
    """Parse the ledger into the reserved donors, the targets and the controls."""
    ledger = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(ledger, dict):
        raise ValueError("expected a ledger object")
    missing = [field for field in LEDGER_FIELDS if field not in ledger]
    if missing:
        raise ValueError(f"missing field(s) {missing} in the ledger")
    undeclared = sorted(set(ledger) - set(LEDGER_FIELDS))
    if undeclared:
        raise ValueError(f"undeclared field(s) {undeclared} in the ledger")
    if ledger["reference"] != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")
    reserved_raw = ledger["reserved_donors"]
    if not isinstance(reserved_raw, list) or not reserved_raw:
        raise ValueError("expected a nonempty reserved_donors array")
    reserved = {parse_identity(value, "reserved donor") for value in reserved_raw}

    targets_raw = ledger["targets"]
    if not isinstance(targets_raw, list) or not targets_raw:
        raise ValueError("expected a nonempty targets array")
    controls_raw = ledger["controls"]
    if not isinstance(controls_raw, list):
        raise ValueError("expected a controls array")

    aliases, seen, arms = {}, set(), {}
    for arm in ARMS:
        arms[arm] = [parse_row(raw, arm, reserved, aliases, seen)
                     for raw in (targets_raw if arm == "targets" else controls_raw)]
    return arms["targets"], arms["controls"], reserved


def tumor_band(depth):
    """Return the tumor depth band of one row."""
    if 20 <= depth <= 29:
        return "20_29"
    if 30 <= depth <= 39:
        return "30_39"
    return None


def normal_band(depth):
    """Return the normal depth band of one row."""
    if 20 <= depth <= 39:
        return "20_39"
    if depth >= 40:
        return "40_plus"
    return None


def ineligibility(row):
    """Return the experimental ineligibility reasons of one row."""
    reasons = []
    if row["tumor_alt"] != EXACT_TUMOR_ALT:
        reasons.append("tumor_alt_not_two")
    if tumor_band(row["tumor_depth"]) is None:
        reasons.append("tumor_depth_out_of_band")
    if row["normal_alt"] != 0:
        reasons.append("normal_alt_not_zero")
    if normal_band(row["normal_depth"]) is None:
        reasons.append("normal_depth_below_20")
    return reasons


def sort_key(row):
    """Return the exact key order of one row."""
    chrom, position, ref, alt = row["key"]
    return (int(chrom[3:]), position, ref, alt)


def stratum_key(view, row, bands):
    """Return the common stratum of one row under one view."""
    tumor, normal = bands
    if view == "exact":
        return (row["sample_id"], row["key"][0], tumor, normal)
    return (row["sample_id"], tumor, normal)


def describe(row):
    """Return the report view of one row."""
    return {"sample_id": row["sample_id"], "donor": row["donor"],
            "key": list(row["key"])}


def match_view(view, targets, controls):
    """Match the eligible targets to the eligible controls under one view."""
    eligible_controls = [row for row in controls if not ineligibility(row)]
    eligible_targets = [row for row in targets if not ineligibility(row)]

    pools = defaultdict(list)
    for control in eligible_controls:
        bands = (tumor_band(control["tumor_depth"]), normal_band(control["normal_depth"]))
        pools[stratum_key(view, control, bands)].append(control)

    groups = defaultdict(list)
    for target in eligible_targets:
        bands = (tumor_band(target["tumor_depth"]), normal_band(target["normal_depth"]))
        groups[stratum_key(view, target, bands)].append(target)

    pairs, entries, used = [], [], set()
    for stratum in sorted(groups):
        members = sorted(groups[stratum], key=sort_key)
        pool = sorted(pools.get(stratum, []), key=sort_key)
        for position, target in enumerate(members):
            available = len(pool)
            matched = None
            if position < len(pool):
                matched = pool[position]
                used.add((matched["sample_id"], matched["key"]))
            bands = (tumor_band(target["tumor_depth"]),
                     normal_band(target["normal_depth"]))
            entries.append({
                "sample_id": target["sample_id"],
                "donor": target["donor"],
                "key": list(target["key"]),
                "tumor_depth": target["tumor_depth"],
                "tumor_alt": target["tumor_alt"],
                "normal_depth": target["normal_depth"],
                "normal_alt": target["normal_alt"],
                "tumor_depth_band": bands[0],
                "normal_depth_band": bands[1],
                "eligible": True,
                "ineligible_reasons": [],
                "available_controls": available,
                "status": "matched" if matched is not None else "unmatched",
                "matched_control": describe(matched) if matched is not None else None,
                "unmatched_reason": None if matched is not None else (
                    "controls_exhausted" if available else "no_eligible_control"),
            })
            if matched is not None:
                pairs.append({
                    "target": describe(target),
                    "control": describe(matched),
                    "tumor_depth_band": bands[0],
                    "normal_depth_band": bands[1],
                })

    for target in targets:
        reasons = ineligibility(target)
        if reasons:
            bands = (tumor_band(target["tumor_depth"]),
                     normal_band(target["normal_depth"]))
            entries.append({
                "sample_id": target["sample_id"],
                "donor": target["donor"],
                "key": list(target["key"]),
                "tumor_depth": target["tumor_depth"],
                "tumor_alt": target["tumor_alt"],
                "normal_depth": target["normal_depth"],
                "normal_alt": target["normal_alt"],
                "tumor_depth_band": bands[0],
                "normal_depth_band": bands[1],
                "eligible": False,
                "ineligible_reasons": reasons,
                "available_controls": 0,
                "status": "ineligible",
                "matched_control": None,
                "unmatched_reason": None,
            })

    entries.sort(key=lambda item: (item["sample_id"], sort_key({"key": item["key"]})))
    pairs.sort(key=lambda item: (item["target"]["sample_id"],
                                  sort_key({"key": item["target"]["key"]})))
    ineligible_targets = [item for item in entries if item["status"] == "ineligible"]
    ineligible_controls = [{"control": describe(row),
                            "ineligible_reasons": ineligibility(row)}
                           for row in controls if ineligibility(row)]
    ineligible_controls.sort(key=lambda item: (item["control"]["sample_id"],
                                               sort_key({"key": item["control"]["key"]})))
    counts = {
        "targets": len(targets),
        "eligible_targets": len(eligible_targets),
        "ineligible_targets": len(ineligible_targets),
        "controls": len(controls),
        "eligible_controls": len(eligible_controls),
        "ineligible_controls": len(ineligible_controls),
        "pairs": len(pairs),
        "matched_targets": len(pairs),
        "unmatched_targets": len(eligible_targets) - len(pairs),
        "used_controls": len(used),
        "unused_controls": len(eligible_controls) - len(used),
        "strata": len(groups),
        "strata_with_controls": len(set(pools) & set(groups)),
    }
    return {"view": view, "counts": counts, "pairs": pairs, "targets": entries,
            "ineligible_targets": ineligible_targets,
            "ineligible_controls": ineligible_controls}


def build(args):
    """Bind the ledger and match the hard omissions to the weak controls."""
    payload, binding = read_bound(args.ledger, args.ledger_sha256)
    targets, controls, reserved = parse_ledger(payload)
    views = {view: match_view(view, targets, controls) for view in VIEWS}
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "model-visible weak Somatic control matching for the six hard omissions",
        "study": "exploratory matching audit; no training authorization, no label "
                 "admission, no class assignment, no independent truth claim",
        "inputs": {"ledger": binding},
        "implementation": {
            "script_sha256": digest(Path(__file__).read_bytes()),
            "shared_helper_sha256": digest(Path(cohort.__file__).read_bytes()),
        },
        "runtime": {"python": platform.python_version()},
        "policy": {
            "primary_train_chromosomes": list(TRAIN_CHROMOSOMES),
            "exact_tumor_alt": EXACT_TUMOR_ALT,
            "tumor_depth_bands": {name: BAND_LABELS[name] for name in TUMOR_BANDS},
            "normal_depth_bands": {name: BAND_LABELS[name] for name in NORMAL_BANDS},
            "eligibility": "tumor ALT exactly two, tumor depth in a matched band, a "
                           "covered model normal with ALT zero and a matched normal "
                           "depth band",
            "ineligible_reasons": INELIGIBLE_REASONS,
            "ineligible_rows": "structurally valid but experimentally ineligible rows are "
                               "kept and counted",
            "exact_view": "the identical aliquot and the identical chromosome",
            "secondary_view": "the chromosome is collapsed inside the same aliquot",
            "pairing": "within each common stratum the targets and the controls are "
                       "sorted by exact key and paired in order until one side is "
                       "exhausted",
            "available_controls": "eligible stratum pool before allocating pairs",
            "coordinate_validation": "the producer verifies GRCh38 bounds and reference bases",
            "control_reuse": "a matched positive is used at most once per view",
            "ordering": "chromosome number, then position, then REF, then ALT",
            "views": list(VIEWS),
        },
        "provenance": {
            "labels_preserved": True,
            "reserved_donors_excluded": sorted(reserved),
            "ledger_binding": binding,
        },
        "views": views,
        "totals": {
            "targets": len(targets),
            "controls": len(controls),
            "exact_pairs": views["exact"]["counts"]["pairs"],
            "secondary_pairs": views["secondary"]["counts"]["pairs"],
        },
        "training_authorized": False,
        "labels_admitted": 0,
        "label_mutated": False,
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("hard control match output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".hard-control-matches-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("hard control match output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError) as error:
        parser.exit(2, f"hard control match audit failed: {error}\n")


if __name__ == "__main__":
    main()
