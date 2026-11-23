#!/usr/bin/env python3
"""Match expanded dual-ALT2 Somatic candidates to released Reference rows.

The audit binds a GRCh38 frame and observation packet by SHA-256. The frame
carries one row per cohort candidate: sample alias, biological patient, exact
allele key [contig, 1-based POS, REF, ALT], a frozen label (Somatic or
Reference), the model pre-cap ALT count and a discovery band. The discovery
band (prior_low_vaf or expanded) describes Somatic candidates only; Reference
rows carry a null band. Reserved patient identities are bound with the frame
and any overlap is rejected, so a reserved patient contributes no row, no
denominator and no pair.

The observation packet supplies the native evidence for exactly the frame
keys, using the ticket 20 count fields: overlap- and BAQ-adjusted tumor
depth and ALT counts, stored proper-pair distinct tumor ALT templates and the
equivalent normal depth and ALT counts. Depth and ALT are jointly null when
the source is unavailable and such a source supplies no zero evidence.

Both labels must carry exact pre-cap ALT two before native evidence is
compared. A Somatic row is eligible under the reused covered-normal-zero
definition: corrected tumor ALT two, at least two independent tumor
templates, an available normal, zero normal ALT and normal depth of at least
20. A Reference row is a candidate under the same two support definitions,
pre-cap ALT two and corrected tumor ALT two.

Every Somatic observation nominates up to eight exact Reference keys from its
own sample. Matching respects those edges and never reuses a Reference row.
Within each sample and corrected tumor depth band (below 20, 20 to 39, 40
plus) the audit computes a maximum-cardinality matching by augmenting paths,
so no cardinality is lost to a greedy choice, and orders neighbours
deterministically by absolute corrected tumor depth difference then allele
key. No minimum-cost optimum is claimed.

The report publishes exact pairs, unmatched eligible positives, row, patient
and label counts including eligibility, and the novel versus previous
positive split. Labels are preserved, the official hold is preserved and no
training is authorized. Output is exploratory.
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

SCHEMA = "wes_alt2_dual_alt2_matches.v1"
REFERENCE = "GRCh38"
LABELS = ("Somatic", "Reference")
DISCOVERY_BANDS = ("prior_low_vaf", "expanded")
HELD_CHROMOSOMES = ("chr1", "chr21", "chr22")
EXACT_SUPPORT = 2
MAX_NOMINATIONS = 8
BANDS = ("below_20", "20_to_39", "40_plus")
BAND_LABELS = {"below_20": "corrected tumor depth below 20",
               "20_to_39": "corrected tumor depth 20 to 39",
               "40_plus": "corrected tumor depth 40 or more"}
MEASUREMENTS = cohort.MEASUREMENTS
COUNT_PAIRS = cohort.COUNT_PAIRS
COVERED_NORMAL_ZERO = "covered_normal_zero"


def parse_label(value):
    """Validate one frozen frame label."""
    if value not in LABELS:
        raise ValueError(f"expected a label in {list(LABELS)}, found {value!r}")
    return value


def parse_band(value, label):
    """Validate the discovery band contract of one frame row."""
    if label == "Somatic":
        if value not in DISCOVERY_BANDS:
            raise ValueError(f"expected a Somatic discovery band in {list(DISCOVERY_BANDS)}, "
                             f"found {value!r}")
        return value
    if value is not None:
        raise ValueError("expected a null discovery band for a Reference row")
    return None


def parse_precap(value, key):
    """Validate the model pre-cap ALT count contract of one frame row."""
    if type(value) is not int:
        raise ValueError(f"expected an integer precap_alt for {key}")
    if value != EXACT_SUPPORT:
        raise ValueError(f"input feature mismatch for {key}: expected pre-cap ALT two, "
                         f"found {value}")
    return value


def parse_frame(payload):
    """Parse the frame into frame rows, reserved patients and a key index."""
    frame = json.loads(payload.decode("utf-8"), object_pairs_hook=cohort.unique_fields)
    if not isinstance(frame, dict):
        raise ValueError("expected a frame object")
    if frame.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} frame")
    reserved = frame.get("reserved_patients")
    if not isinstance(reserved, list):
        raise ValueError("expected a reserved patient list")
    reserved_patients = {cohort.parse_identity(value, "reserved patient")
                         for value in reserved}
    rows = frame.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty frame row list")
    records, patients, index = [], {}, {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected frame row objects")
        sample_id = cohort.parse_identity(row.get("sample_id"), "sample")
        patient_id = cohort.parse_identity(row.get("patient_id"), "patient")
        key = cohort.parse_key(row.get("key"), "frame")
        label = parse_label(row.get("label"))
        if patient_id in reserved_patients:
            raise ValueError(f"reserved patient identity {patient_id} appears in the frame")
        if patients.setdefault(sample_id, patient_id) != patient_id:
            raise ValueError(f"inconsistent sample identity for {sample_id}")
        if not key[0].startswith("chr") or len(key[0]) == 3:
            raise ValueError(f"expected a chr-prefixed frame contig for {key}")
        if key[0] in HELD_CHROMOSOMES:
            raise ValueError(f"held chromosome row {key[0]} is not allowed in the frame")
        if (sample_id, key) in index:
            raise ValueError(f"duplicate sample-allele key for {sample_id} at {key}")
        precap_alt = parse_precap(row.get("precap_alt"), key)
        if "discovery_band" not in row:
            raise ValueError(f"missing discovery_band for {sample_id} at {key}")
        band = parse_band(row["discovery_band"], label)
        index[(sample_id, key)] = len(records)
        records.append({"sample_id": sample_id, "patient_id": patient_id, "key": key,
                        "label": label, "precap_alt": precap_alt,
                        "discovery_band": band})
    return records, reserved_patients, index


def parse_nominations(value, sample_id, key, index, records):
    """Validate one Somatic nomination list against the frame."""
    if not isinstance(value, list):
        raise ValueError(f"expected a nominated_reference_keys list for {sample_id} at {key}")
    if len(value) > MAX_NOMINATIONS:
        raise ValueError(f"expected at most {MAX_NOMINATIONS} nominated reference keys for "
                         f"{sample_id} at {key}")
    nominations, seen = [], set()
    for raw in value:
        nominated = cohort.parse_key(raw, "nomination")
        position = index.get((sample_id, nominated))
        if position is None:
            raise ValueError(f"nominated key {list(nominated)} is outside the frame for "
                             f"{sample_id}")
        if records[position]["label"] != "Reference":
            raise ValueError(f"nominated key {list(nominated)} is not a Reference frame row "
                             f"for {sample_id}")
        if nominated in seen:
            raise ValueError(f"duplicate nominated reference key {list(nominated)} for "
                             f"{sample_id} at {key}")
        seen.add(nominated)
        nominations.append(nominated)
    return nominations


def parse_observations(payload, records, index):
    """Parse the observation packet into keyed counts and nominations."""
    document = json.loads(payload.decode("utf-8"), object_pairs_hook=cohort.unique_fields)
    if not isinstance(document, dict):
        raise ValueError("expected an observation object")
    if document.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} observation table")
    rows = document.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty observation row list")
    expected = {(entry["sample_id"], entry["key"]) for entry in records}
    observations = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected observation row objects")
        sample_id = cohort.parse_identity(row.get("sample_id"), "sample")
        key = cohort.parse_key(row.get("key"), "observation")
        if (sample_id, key) in observations:
            raise ValueError(f"duplicate observation for {sample_id} at {key}")
        if (sample_id, key) not in expected:
            raise ValueError(f"extra observation for {sample_id} at {key} outside the frame")
        frame_row = records[index[(sample_id, key)]]
        for shared in ("label", "precap_alt"):
            if shared in row and row[shared] != frame_row[shared]:
                raise ValueError(f"input feature mismatch for {sample_id} at {key}: "
                                 f"{shared} disagrees between the frame and the observations")
        missing = [field for field in MEASUREMENTS if field not in row]
        if missing:
            raise ValueError(f"missing measurement fields for {sample_id} at {key}: {missing}")
        counts = {}
        for depth_field, alt_field in COUNT_PAIRS:
            depth, alt = cohort.parse_counts(row.get(depth_field), row.get(alt_field),
                                             depth_field[:-6], key)
            counts[depth_field] = depth
            counts[alt_field] = alt
        templates = row.get("tumor_alt_templates")
        if templates is not None and (type(templates) is not int or templates < 0):
            raise ValueError(f"expected a nonnegative integer tumor_alt_templates for {key}")
        counts["tumor_alt_templates"] = templates
        if frame_row["label"] == "Somatic":
            if "nominated_reference_keys" not in row:
                raise ValueError(f"missing nominated_reference_keys for {sample_id} at {key}")
            nominations = parse_nominations(row.get("nominated_reference_keys"), sample_id,
                                            key, index, records)
        else:
            if "nominated_reference_keys" in row:
                raise ValueError(f"unexpected nominated_reference_keys for {sample_id} at {key}")
            nominations = []
        observations[(sample_id, key)] = {"counts": counts, "nominations": nominations}
    for sample_id, key in sorted(expected):
        if (sample_id, key) not in observations:
            raise ValueError(f"missing observation for {sample_id} at {key}")
    return observations


def depth_band(depth):
    """Return the corrected tumor depth band of one observation."""
    if depth < 20:
        return "below_20"
    if depth < 40:
        return "20_to_39"
    return "40_plus"


def eligible(counts):
    return cohort.classify(counts) == COVERED_NORMAL_ZERO


def maximum_matching(adjacency):
    """Find a deterministic maximum-cardinality match by augmenting paths."""
    matches = {}
    holders = {}
    for first in range(len(adjacency)):
        queue = [first]
        parents = {}
        seen = {first}
        free = None
        for current in queue:
            for neighbour in adjacency[current]:
                if neighbour in parents:
                    continue
                parents[neighbour] = current
                if neighbour not in holders:
                    free = neighbour
                    break
                holder = holders[neighbour]
                if holder not in seen:
                    seen.add(holder)
                    queue.append(holder)
            if free is not None:
                break
        while free is not None:
            new_holder = parents[free]
            previous = matches.get(new_holder)
            matches[new_holder] = free
            holders[free] = new_holder
            free = previous
    return matches


def match_pairs(records, observations):
    """Match eligible Somatic rows to candidate Reference rows."""
    somatics, candidates = [], {}
    for entry in records:
        counts = observations[(entry["sample_id"], entry["key"])]["counts"]
        if entry["label"] == "Somatic":
            if not eligible(counts):
                continue
            somatics.append((entry, counts))
        else:
            if not eligible(counts):
                continue
            candidates[(entry["sample_id"], entry["key"])] = (entry, counts)

    groups = {}
    for entry, counts in somatics:
        group = (entry["sample_id"], depth_band(counts["tumor_depth"]))
        groups.setdefault(group, []).append((entry, counts))

    pairs = []
    for group in sorted(groups):
        members = sorted(groups[group],
                         key=lambda item: (item[0]["key"], item[0]["patient_id"]))
        left = []
        adjacency = []
        for entry, counts in members:
            nominated = observations[(entry["sample_id"], entry["key"])]["nominations"]
            neighbours = [key for key in nominated if (group[0], key) in candidates
                          and depth_band(candidates[group[0], key][1]["tumor_depth"]) == group[1]]
            neighbours.sort(key=lambda key: (abs(counts["tumor_depth"]
                                                 - candidates[(group[0], key)][1]["tumor_depth"]),
                                             key))
            left.append((entry, counts))
            adjacency.append(neighbours)
        for index, reference_key in maximum_matching(adjacency).items():
            somatic_entry, somatic_counts = left[index]
            reference_entry, reference_counts = candidates[(group[0], reference_key)]
            pairs.append({
                "sample_id": somatic_entry["sample_id"],
                "patient_id": somatic_entry["patient_id"],
                "somatic_key": list(somatic_entry["key"]),
                "reference_key": list(reference_entry["key"]),
                "somatic_depth": somatic_counts["tumor_depth"],
                "reference_depth": reference_counts["tumor_depth"],
                "discovery_band": somatic_entry["discovery_band"],
            })
    pairs.sort(key=lambda pair: (pair["sample_id"], tuple(pair["somatic_key"])))
    return pairs


def summarize(records, observations, pairs):
    """Summarize rows, labels, eligibility, patients and the band split."""
    matched_somatic = {(pair["sample_id"], tuple(pair["somatic_key"])) for pair in pairs}
    matched_reference = {(pair["sample_id"], tuple(pair["reference_key"])): pair for pair in pairs}

    labels = {name: {"rows": 0, "patients": set(), "eligible_rows": 0,
                     "eligible_patients": set(), "candidate_rows": 0}
              for name in LABELS}
    states = {}
    unmatched, eligible_somatic_rows = [], []
    patients = {}
    bands = {name: {"rows": 0, "patients": set(), "eligible_rows": 0,
                    "matched_pairs": 0, "unmatched_positives": 0}
             for name in DISCOVERY_BANDS}
    for entry in records:
        observation = observations[(entry["sample_id"], entry["key"])]
        counts = observation["counts"]
        state = cohort.classify(counts)
        states[state] = states.get(state, 0) + 1
        summary = labels[entry["label"]]
        summary["rows"] += 1
        summary["patients"].add(entry["patient_id"])
        patient = patients.setdefault(entry["patient_id"], {
            "somatic_rows": 0, "reference_rows": 0, "eligible_somatic_rows": 0,
            "matched_pairs": 0})
        if entry["label"] == "Somatic":
            patient["somatic_rows"] += 1
            band = bands[entry["discovery_band"]]
            band["rows"] += 1
            band["patients"].add(entry["patient_id"])
            if state == COVERED_NORMAL_ZERO:
                summary["eligible_rows"] += 1
                summary["eligible_patients"].add(entry["patient_id"])
                patient["eligible_somatic_rows"] += 1
                band["eligible_rows"] += 1
                eligible_somatic_rows.append(entry)
                if (entry["sample_id"], entry["key"]) not in matched_somatic:
                    unmatched.append(entry)
                    band["unmatched_positives"] += 1
        else:
            patient["reference_rows"] += 1
            if eligible(counts):
                summary["candidate_rows"] += 1
                summary["eligible_rows"] += 1
                summary["eligible_patients"].add(entry["patient_id"])
        if (entry["sample_id"], entry["key"]) in matched_reference:
            patient["matched_pairs"] += 1
            band_match = matched_reference[entry["sample_id"], entry["key"]]
            bands[band_match["discovery_band"]]["matched_pairs"] += 1

    unmatched_positives = []
    for entry in sorted(unmatched, key=lambda item: (item["sample_id"], item["key"])):
        counts = observations[(entry["sample_id"], entry["key"])]["counts"]
        unmatched_positives.append({
            "sample_id": entry["sample_id"],
            "patient_id": entry["patient_id"],
            "key": list(entry["key"]),
            "discovery_band": entry["discovery_band"],
            "tumor_depth": counts["tumor_depth"],
            "state": COVERED_NORMAL_ZERO,
        })

    label_counts = {}
    for name in LABELS:
        summary = labels[name]
        label_counts[name] = {
            "rows": summary["rows"],
            "patients": len(summary["patients"]),
            "eligible_rows": summary["eligible_rows"],
            "eligible_patients": len(summary["eligible_patients"]),
            "candidate_rows": summary["candidate_rows"],
        }
    band_counts = {}
    for name in DISCOVERY_BANDS:
        band = bands[name]
        band_counts[name] = {
            "rows": band["rows"],
            "patients": len(band["patients"]),
            "eligible_rows": band["eligible_rows"],
            "matched_pairs": band["matched_pairs"],
            "unmatched_positives": band["unmatched_positives"],
        }
    return {
        "labels": label_counts,
        "unmatched_positives": unmatched_positives,
        "states": dict(sorted(states.items())),
        "eligibility": {
            "definition": "covered_normal_zero",
            "eligible_somatic_rows": len(eligible_somatic_rows),
            "eligible_somatic_patients": len({entry["patient_id"]
                                              for entry in eligible_somatic_rows}),
            "ineligible_somatic_rows": labels["Somatic"]["rows"] - len(eligible_somatic_rows),
            "reference_candidate_rows": labels["Reference"]["candidate_rows"],
        },
        "patients": {name: dict(counts) for name, counts in sorted(patients.items())},
        "discovery_bands": band_counts,
    }


def build(args):
    """Bind both inputs and match the expanded dual-ALT2 cohort."""
    frame_payload, frame_binding = read_bound(args.frame, args.frame_sha256)
    observation_payload, observation_binding = read_bound(args.observations,
                                                          args.observations_sha256)
    records, reserved_patients, index = parse_frame(frame_payload)
    observations = parse_observations(observation_payload, records, index)
    pairs = match_pairs(records, observations)
    summary = summarize(records, observations, pairs)
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "expanded dual-ALT2 cohort Somatic to Reference matching on exact "
                 "pre-cap ALT two support",
        "study": "exploratory matching audit; no training authorization, no label "
                 "mutation, no independent truth claim, no minimum-cost optimum claim",
        "inputs": {"frame": frame_binding, "observations": observation_binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes()),
                           "eligibility_module_sha256": digest(Path(cohort.__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "labels": list(LABELS),
            "discovery_bands": list(DISCOVERY_BANDS),
            "held_chromosomes": list(HELD_CHROMOSOMES),
            "reserved_patients": sorted(reserved_patients),
            "exact_precap_alt": EXACT_SUPPORT,
            "exact_corrected_tumor_alt": EXACT_SUPPORT,
            "minimum_tumor_templates": cohort.MINIMUM_TEMPLATES,
            "shallow_normal_depth": cohort.SHALLOW_NORMAL_DEPTH,
            "eligibility": "covered_normal_zero reused from the cohort low-support audit",
            "reference_candidate": "exact pre-cap ALT two and covered normal zero eligibility",
            "depth_bands": {name: BAND_LABELS[name] for name in BANDS},
            "maximum_nominations": MAX_NOMINATIONS,
            "matching": "maximum-cardinality non-reused matching by augmenting paths "
                        "within each sample and depth band",
            "neighbor_order": "absolute corrected tumor depth difference then allele key",
            "somatic_order": "allele key then patient",
            "unit_of_eligibility": "biological patient",
            "extra_fields_ignored": True,
        },
        "provenance": {
            "labels_preserved": True,
            "official_hold_preserved": True,
            "held_chromosomes_excluded": list(HELD_CHROMOSOMES),
            "reserved_patients_excluded": sorted(reserved_patients),
            "frame_binding": frame_binding,
            "observations_binding": observation_binding,
        },
        "pairs": pairs,
        "unmatched_positives": summary["unmatched_positives"],
        "labels": summary["labels"],
        "states": summary["states"],
        "eligibility": summary["eligibility"],
        "patients": summary["patients"],
        "discovery_bands": summary["discovery_bands"],
        "totals": {
            "rows": sum(summary["labels"][name]["rows"] for name in LABELS),
            "patients": len(summary["patients"]),
            "samples": len({entry["sample_id"] for entry in records}),
            "pairs": len(pairs),
            "unmatched_positives": len(summary["unmatched_positives"]),
        },
        "training_authorized": False,
        "label_mutated": False,
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("dual-ALT2 match output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".dual-alt2-matches-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("dual-ALT2 match output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for option in ("frame", "observations", "outdir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    for option in ("frame-sha256", "observations-sha256"):
        parser.add_argument(f"--{option}", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError) as error:
        parser.exit(2, f"dual-ALT2 match audit failed: {error}\n")


if __name__ == "__main__":
    main()
