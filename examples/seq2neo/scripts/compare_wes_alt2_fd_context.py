#!/usr/bin/env python3
"""Compare WES-only context features on the fixed FD corrected-ALT2 calls.

The audit binds a fixed FD frame and a WES-only context feature table by
SHA-256 and applies one frozen rule: a candidate is flagged when any of
its placement, geometry or haplotype features is true. Unknown features
are null and never remove a candidate on their own.

The frame input is a JSON document with a ``reference`` of ``GRCh38`` and a
list of rows. Every row carries an exact allele key ``[CHROM, POS, REF,
ALT]``, a ``group`` of ``retained_proxy`` or ``highconf``, a nonempty
``modes`` list of ``dna`` and/or ``dna_rna`` and a ``raw_alt_band`` of
``le2`` or ``ge3``. Unrelated extra fields are ignored.

The feature input is a JSON document with a ``reference`` of ``GRCh38`` and
a list of rows. Every row carries the same exact allele key, a nonnegative
integer ``depth`` and the features ``placement``, ``geometry`` and
``haplotype``, each true, false or null. Unrelated extra fields are
ignored.

The comparison is read-only. It emits no learned threshold, edits no calls
or labels and reaches no release decision. A mode passes the exploratory
screen only with zero control losses and at least 20% proxy removals, and
both modes must pass.
"""

import argparse
import hashlib
import json
import os
import platform
import tempfile
from pathlib import Path

SCHEMA = "wes_alt2_fd_context.v1"
REFERENCE = "GRCh38"
GROUPS = ("retained_proxy", "highconf")
BANDS = ("le2", "ge3")
MODES = ("dna", "dna_rna")
SCOPES = ("union", "dna", "dna_rna")
FEATURES = ("placement", "geometry", "haplotype")
BASES = ("A", "C", "G", "T")
DEPTH_BANDS = (("lt20", 0, 19), ("dp20_59", 20, 59), ("ge60", 60, None))


def digest(payload):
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


def parse_frame(payload):
    """Parse the fixed FD frame into keyed group, mode and band records."""
    frame = json.loads(payload.decode("utf-8"))
    if not isinstance(frame, dict):
        raise ValueError("expected a frame object")
    if frame.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} frame")
    rows = frame.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty frame row list")
    records = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected frame row objects")
        raw_key = row.get("key")
        if not isinstance(raw_key, list) or len(raw_key) != 4:
            raise ValueError("expected a four-element allele key")
        key = canonical_key(*raw_key)
        group = row.get("group")
        if group not in GROUPS:
            raise ValueError(f"unexpected frame group {group} for {key}")
        band = row.get("raw_alt_band")
        if band not in BANDS:
            raise ValueError(f"unexpected raw ALT band {band} for {key}")
        modes = row.get("modes")
        if not isinstance(modes, list) or not modes:
            raise ValueError(f"expected a nonempty mode list for {key}")
        if len(set(modes)) != len(modes) or set(modes) - set(MODES):
            raise ValueError(f"unexpected frame modes {modes} for {key}")
        if key in records:
            raise ValueError(f"duplicate frame allele {key}")
        records[key] = {"group": group, "band": band, "modes": tuple(sorted(modes))}
    return records


def parse_feature_value(value, label):
    """Accept only true, false or null for one context feature."""
    if value is None or value is True or value is False:
        return value
    raise ValueError(f"expected true, false or null for {label}")


def parse_features(payload):
    """Parse the WES-only context feature table into keyed records."""
    document = json.loads(payload.decode("utf-8"))
    if not isinstance(document, dict):
        raise ValueError("expected a feature object")
    if document.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} feature table")
    rows = document.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty feature row list")
    records = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected feature row objects")
        raw_key = row.get("key")
        if not isinstance(raw_key, list) or len(raw_key) != 4:
            raise ValueError("expected a four-element allele key")
        key = canonical_key(*raw_key)
        depth = row.get("depth")
        if type(depth) is not int or depth < 0:
            raise ValueError(f"expected a nonnegative integer depth for {key}")
        values = {}
        for feature in FEATURES:
            if feature not in row:
                raise ValueError(f"missing {feature} feature for {key}")
            values[feature] = parse_feature_value(row.get(feature), f"{feature} of {key}")
        if key in records:
            raise ValueError(f"duplicate feature allele {key}")
        records[key] = {"depth": depth, "features": values}
    return records


def depth_band(depth):
    """Return the frozen depth stratum label for one depth."""
    for label, low, high in DEPTH_BANDS:
        if depth >= low and (high is None or depth <= high):
            return label
    raise ValueError(f"unclassified depth {depth}")


def flagged(record):
    """True when any context feature is true for this key."""
    return any(record["features"][feature] is True for feature in FEATURES)


def feature_counts(keys, records):
    """Count flagged and unassessed observations per feature."""
    counts = {}
    for feature in FEATURES:
        flagged_count = 0
        unassessed = 0
        for key in keys:
            value = records[key]["features"][feature]
            if value is True:
                flagged_count += 1
            elif value is None:
                unassessed += 1
        counts[feature] = {"flagged": flagged_count, "unassessed": unassessed}
    return counts


def removal_rate(rows, removed):
    """Return the removal fraction, or null when the population is empty."""
    if not rows:
        return None
    return round(removed / rows, 6)


def summarize_group(keys, records):
    """Describe one group population inside one scope."""
    sorted_keys = sorted(keys)
    removed = [key for key in sorted_keys if flagged(records[key])]
    return {
        "rows": len(sorted_keys),
        "keys": [list(key) for key in sorted_keys],
        "removed_keys": [list(key) for key in removed],
        "removed": len(removed),
        "removal_rate": removal_rate(len(sorted_keys), len(removed)),
        "features": feature_counts(sorted_keys, records),
    }


def summarize_strata(keys, records, frame):
    """Describe each raw ALT band crossed with each depth stratum."""
    strata = {}
    for band in BANDS:
        strata[band] = {}
        for label, _low, _high in DEPTH_BANDS:
            members = [key for key in sorted(keys)
                       if frame[key]["band"] == band
                       and depth_band(records[key]["depth"]) == label]
            removed = [key for key in members if flagged(records[key])]
            entry = {
                "rows": len(members),
                "keys": [list(key) for key in members],
                "removed_keys": [list(key) for key in removed],
                "removed": len(removed),
            }
            for group in GROUPS:
                group_rows = [key for key in members if frame[key]["group"] == group]
                entry[group] = summarize_group(group_rows, records)
            entry["proxy_removal_rate"] = entry["retained_proxy"]["removal_rate"]
            entry["control_removal_rate"] = entry["highconf"]["removal_rate"]
            strata[band][label] = entry
    return strata


def summarize_scope(keys, records, frame):
    """Describe one scope: overall, per group and per support stratum."""
    sorted_keys = sorted(keys)
    removed = [key for key in sorted_keys if flagged(records[key])]
    scope = {
        "rows": len(sorted_keys),
        "keys": [list(key) for key in sorted_keys],
        "removed_keys": [list(key) for key in removed],
        "removed": len(removed),
        "removal_rate": removal_rate(len(sorted_keys), len(removed)),
        "features": feature_counts(sorted_keys, records),
        "strata": summarize_strata(sorted_keys, records, frame),
    }
    for group in GROUPS:
        scope[group] = summarize_group([key for key in sorted_keys
                                        if frame[key]["group"] == group], records)
    return scope


def mode_gate(scope):
    """Evaluate the frozen feasibility screen for one mode."""
    proxies = scope["retained_proxy"]["rows"]
    controls = scope["highconf"]["rows"]
    proxy_removals = scope["retained_proxy"]["removed"]
    control_losses = scope["highconf"]["removed"]
    feasible = proxies >= 1 and controls >= 1
    threshold_met = proxies > 0 and proxy_removals * 5 >= proxies
    return {
        "proxies": proxies,
        "proxy_removals": proxy_removals,
        "proxy_removal_rate": removal_rate(proxies, proxy_removals),
        "controls": controls,
        "control_losses": control_losses,
        "control_loss_keys": scope["highconf"]["removed_keys"],
        "feasible": feasible,
        "removal_threshold_met": threshold_met,
        "pass": bool(feasible and threshold_met and control_losses == 0),
    }


def build(args):
    """Bind both inputs and compare the fixed frame against the features."""
    frame_payload, frame_binding = read_bound(args.frame, args.frame_sha256)
    feature_payload, feature_binding = read_bound(args.features, args.features_sha256)
    frame = parse_frame(frame_payload)
    records = parse_features(feature_payload)
    missing = set(frame) - set(records)
    if missing:
        raise ValueError(f"feature table is missing {len(missing)} frame alleles")
    extra = set(records) - set(frame)
    if extra:
        raise ValueError(f"feature table contains {len(extra)} alleles outside the frame population")
    scopes = {}
    for scope in SCOPES:
        if scope == "union":
            members = set(frame)
        else:
            members = {key for key in frame if scope in frame[key]["modes"]}
        scopes[scope] = summarize_scope(members, records, frame)
    gates = {mode: mode_gate(scopes[mode]) for mode in MODES}
    both_pass = all(gate["pass"] for gate in gates.values())
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "fixed WES-only context comparison on FD corrected-ALT2 calls",
        "study": "exploratory feasibility screen; no training, no rule selection",
        "inputs": {"frame": frame_binding, "features": feature_binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "rule": "flag if any feature is true; null never removes a candidate alone",
            "features": list(FEATURES),
            "groups": list(GROUPS),
            "bands": list(BANDS),
            "modes": list(MODES),
            "depth_bands": [label for label, _low, _high in DEPTH_BANDS],
            "proxy_removal_threshold": "removed*5>=proxies",
            "control_loss_allowed": 0,
            "both_modes_must_pass": True,
        },
        "frame": {
            "rows": len(frame),
            "groups": {group: sum(1 for row in frame.values() if row["group"] == group)
                       for group in GROUPS},
            "bands": {band: sum(1 for row in frame.values() if row["band"] == band)
                      for band in BANDS},
            "modes": {mode: sum(1 for row in frame.values() if mode in row["modes"])
                      for mode in MODES},
            "extra_fields_ignored": True,
        },
        "features": feature_counts(sorted(frame), records),
        "scopes": scopes,
        "gates": {**gates, "both_pass": both_pass},
        "both_pass": both_pass,
        "totals": {
            "rows": len(frame),
            "removed": scopes["union"]["removed"],
            "unassessed": {feature: scopes["union"]["features"][feature]["unassessed"]
                           for feature in FEATURES},
        },
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("context comparison output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".fd-wes-context-", dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("context comparison output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for option in ("frame", "features", "outdir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    for option in ("frame-sha256", "features-sha256"):
        parser.add_argument(f"--{option}", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        parser.exit(2, f"FD WES context comparison failed: {error}\n")


if __name__ == "__main__":
    main()
