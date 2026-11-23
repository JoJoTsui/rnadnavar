#!/usr/bin/env python3
"""Trace FD low-support ALT templates into the archived model inputs.

The audit binds a frozen matched frame and a checksum-bound observation
table, then follows one exact allele key per mode through four measured
counts: BAM ALT templates, selected ALT templates, encoded ALT templates
and model-input ALT templates. Every observation carries a completeness
flag that states whether the tracked template matched its BAM name and a
valid ALT center in the selected, encoded or collated representation.

The frame input is a JSON document with a ``reference`` of ``GRCh38`` and a
``pairs`` list. Every pair carries an exact case allele key
``[CHROM, POS, REF, ALT]``, an exact control allele key, a
``raw_alt_band`` of ``le2`` or ``ge3`` and the matched ``case_bam_depth``
and ``control_bam_depth``. Unrelated extra fields are ignored.

The observation input is a JSON document with a ``reference`` of ``GRCh38``
and a ``rows`` list. Every row carries an exact allele key, a ``mode`` of
``dna`` or ``dna_rna``, the four nonnegative template counts and a Boolean
``complete_identity``. Unrelated extra fields are ignored.

An observation with fewer than two BAM ALT templates, or with an
incomplete identity, is ``unresolved``. A complete observation with at
least two BAM ALT templates reports the first decreasing step as
``selection_loss``, ``encoding_loss`` or ``collation_loss``, or
``preserved`` when no step decreases. Every later decrease is reported
through exact counts.

The audit is read-only and descriptive. It edits no weights, calls or
labels, it makes no release decision and it asserts no causal claim about
where the evidence was lost.
"""

import argparse
import hashlib
import json
import os
import platform
import tempfile
from pathlib import Path

SCHEMA = "wes_alt2_fd_input_trace.v1"
REFERENCE = "GRCh38"
MODES = ("dna", "dna_rna")
ROLES = ("case", "control")
BANDS = ("le2", "ge3")
BASES = ("A", "C", "G", "T")
STATES = ("unresolved", "selection_loss", "encoding_loss", "collation_loss", "preserved")
STEPS = ("selection", "encoding", "collation")
COUNT_FIELDS = ("bam_alt_templates", "selected_alt_templates",
                "encoded_alt_templates", "model_input_alt_templates")
STEP_LOSS_STATE = {"selection": "selection_loss",
                   "encoding": "encoding_loss",
                   "collation": "collation_loss"}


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


def canonical_key(chrom, position, ref, alt):
    """Validate and normalize one exact allele key."""
    if not isinstance(chrom, str) or not chrom:
        raise ValueError(f"invalid canonical SNV {(chrom, position, ref, alt)}")
    if type(position) is not int or position < 1:
        raise ValueError(f"invalid canonical SNV {(chrom, position, ref, alt)}")
    if ref not in BASES or alt not in BASES or ref == alt:
        raise ValueError(f"invalid canonical SNV {(chrom, position, ref, alt)}")
    return (chrom, position, ref, alt)


def parse_key(raw_key, label):
    """Validate one four-element allele key field."""
    if not isinstance(raw_key, list) or len(raw_key) != 4:
        raise ValueError(f"expected a four-element allele key for {label}")
    return canonical_key(*raw_key)


def unique_fields(pairs):
    result = {}
    for name, value in pairs:
        if name in result:
            raise ValueError(f"duplicate JSON field {name!r}")
        result[name] = value
    return result


def parse_frame(payload):
    """Parse the matched frame into keyed pair records."""
    frame = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(frame, dict):
        raise ValueError("expected a frame object")
    if frame.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} frame")
    pairs = frame.get("pairs")
    if not isinstance(pairs, list) or not pairs:
        raise ValueError("expected a nonempty frame pair list")
    records = {}
    roles = {}
    for pair in pairs:
        if not isinstance(pair, dict):
            raise ValueError("expected frame pair objects")
        case = parse_key(pair.get("case"), "case")
        control = parse_key(pair.get("control"), "control")
        if case == control:
            raise ValueError(f"repeated pair member {case}")
        band = pair.get("raw_alt_band")
        if band not in BANDS:
            raise ValueError(f"unexpected raw ALT band {band}")
        depths = {}
        for role in ROLES:
            depth = pair.get(f"{role}_bam_depth")
            if type(depth) is not int or depth < 0:
                raise ValueError(f"expected a nonnegative integer {role}_bam_depth "
                                 f"for {case if role == 'case' else control}")
            depths[role] = depth
        for role, key in (("case", case), ("control", control)):
            if key in roles:
                if roles[key] != role:
                    raise ValueError(f"mixed match role for {key}")
                raise ValueError(f"duplicate pair member {key}")
            roles[key] = role
        records[len(records)] = {"case": case, "control": control, "band": band,
                                 "depths": depths}
    return records


def parse_count(value, field, key):
    """Validate one nonnegative integer template count."""
    if type(value) is not int or value < 0:
        raise ValueError(f"expected a nonnegative integer {field} for {key}")
    return value


def parse_observations(payload, frame):
    """Parse the observation table into keyed per-mode records."""
    document = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(document, dict):
        raise ValueError("expected an observation object")
    if document.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} observation table")
    rows = document.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty observation row list")
    expected = {}
    for record in frame.values():
        for role in ROLES:
            expected[record[role]] = record["depths"][role]
    records = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected observation row objects")
        key = parse_key(row.get("key"), "observation")
        mode = row.get("mode")
        if mode not in MODES:
            raise ValueError(f"unexpected observation mode {mode} for {key}")
        complete = row.get("complete_identity")
        if not isinstance(complete, bool):
            raise ValueError(f"expected a Boolean complete_identity for {key}")
        counts = {field: parse_count(row.get(field), field, key) for field in COUNT_FIELDS}
        if key not in expected:
            raise ValueError(f"observation allele {key} lies outside the frame population")
        if (key, mode) in records:
            raise ValueError(f"duplicate observation for {key} in mode {mode}")
        depth = expected[key]
        for field in COUNT_FIELDS:
            if counts[field] > depth:
                raise ValueError(f"{field} exceeds the matched BAM depth {depth} for {key}")
        for earlier, later in zip(COUNT_FIELDS, COUNT_FIELDS[1:]):
            if counts[later] > counts[earlier]:
                raise ValueError(f"{later} cannot exceed {earlier} for {key}")
        records[(key, mode)] = {"counts": counts, "complete_identity": complete,
                                "depth": depth}
    for key in expected:
        for mode in MODES:
            if (key, mode) not in records:
                raise ValueError(f"missing observation for {key} in mode {mode}")
    for key in sorted(expected):
        bam_counts = {records[(key, mode)]["counts"]["bam_alt_templates"] for mode in MODES}
        if len(bam_counts) != 1:
            raise ValueError(f"inconsistent BAM ALT template counts across modes for {key}")
    return records


def classify(record):
    """Classify one observation into a state with its loss steps."""
    counts = record["counts"]
    if not record["complete_identity"] or counts["bam_alt_templates"] < 2:
        return {"state": "unresolved", "first_loss_step": None, "losses": []}
    chain = (("selection", counts["bam_alt_templates"], counts["selected_alt_templates"]),
             ("encoding", counts["selected_alt_templates"], counts["encoded_alt_templates"]),
             ("collation", counts["encoded_alt_templates"], counts["model_input_alt_templates"]))
    losses = [{"step": step, "from": before, "to": after}
              for step, before, after in chain if after < before]
    if not losses:
        return {"state": "preserved", "first_loss_step": None, "losses": []}
    first = losses[0]["step"]
    return {"state": STEP_LOSS_STATE[first], "first_loss_step": first, "losses": losses}


def state_counts(observations):
    """Count every state for one role population."""
    counts = {state: 0 for state in STATES}
    for observation in observations:
        counts[observation["state"]] += 1
    return counts


def summarize_mode(mode, records, frame, roles):
    """Summarize one mode for one role population."""
    observations = []
    for role in roles:
        for record in frame.values():
            key = record[role]
            entry = records[(key, mode)]
            verdict = classify(entry)
            observations.append({
                "key": list(key),
                "mode": mode,
                "role": role,
                "state": verdict["state"],
                "first_loss_step": verdict["first_loss_step"],
                "losses": verdict["losses"],
                "bam_alt_templates": entry["counts"]["bam_alt_templates"],
                "selected_alt_templates": entry["counts"]["selected_alt_templates"],
                "encoded_alt_templates": entry["counts"]["encoded_alt_templates"],
                "model_input_alt_templates": entry["counts"]["model_input_alt_templates"],
                "complete_identity": entry["complete_identity"],
                "matched_bam_depth": entry["depth"],
            })
    observations.sort(key=lambda item: (item["role"], tuple(item["key"])))
    summary = {}
    for role in roles:
        population = [item for item in observations if item["role"] == role]
        summary[role] = {"rows": len(population),
                         "states": state_counts(population),
                         "keys": [item["key"] for item in population]}
    return summary, observations


def build(args):
    """Bind both inputs and trace the archived model input counts."""
    frame_payload, frame_binding = read_bound(args.frame, args.frame_sha256)
    observation_payload, observation_binding = read_bound(args.observations,
                                                         args.observations_sha256)
    frame = parse_frame(frame_payload)
    records = parse_observations(observation_payload, frame)
    modes = {}
    for mode in MODES:
        summary, observations = summarize_mode(mode, records, frame, ROLES)
        by_key = {tuple(row["key"]): row["state"] for row in observations}
        pairs = [
            {"case": list(pair["case"]), "control": list(pair["control"]),
             "raw_alt_band": pair["band"], "case_bam_depth": pair["depths"]["case"],
             "control_bam_depth": pair["depths"]["control"],
             "case_state": by_key[pair["case"]], "control_state": by_key[pair["control"]]}
            for pair in frame.values()
        ]
        modes[mode] = {**summary, "observations": observations, "pairs": pairs}
    bands = {band: sum(1 for record in frame.values() if record["band"] == band)
             for band in BANDS}
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "FD low-support ALT template trace into the archived model inputs",
        "study": "same-donor mechanistic trace; descriptive only, no model edits or training",
        "inputs": {"frame": frame_binding, "observations": observation_binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "states": list(STATES),
            "steps": list(STEPS),
            "modes": list(MODES),
            "roles": list(ROLES),
            "bands": list(BANDS),
            "baseline_rule": "fewer than two BAM ALT templates or incomplete identity is unresolved",
            "count_order": list(COUNT_FIELDS),
            "count_rule": "later counts cannot exceed earlier counts or the matched BAM depth",
        },
        "frame": {
            "pairs": len(frame),
            "case_rows": len(frame),
            "control_rows": len(frame),
            "bands": bands,
            "extra_fields_ignored": True,
        },
        "modes": modes,
        "totals": {"pairs": len(frame)},
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("FD input trace output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".fd-input-trace-", dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("FD input trace output directory must be fresh")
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
        parser.exit(2, f"FD input trace audit failed: {error}\n")


if __name__ == "__main__":
    main()
