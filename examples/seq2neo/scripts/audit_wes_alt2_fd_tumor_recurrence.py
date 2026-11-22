#!/usr/bin/env python3
"""Measure cross-library tumor recurrence for full FD residual alleles.

The audit binds the prior full FD tumor-geometry JSON and a WGS tumor
observation table by SHA-256, preserves each exact allele's group and raw FD
ALT band, and describes whether the tumor ALT signal recurs in both WGS
libraries of the same donor.

The geometry input is a JSON document with a ``reference`` of ``GRCh38`` and
a list of rows. Every row carries an exact allele key ``[CHROM, POS, REF,
ALT]``, a ``group`` of ``retained_proxy`` or ``highconf`` and a
``raw_alt_band`` of ``le2`` or ``ge3``. Unrelated extra fields are ignored.

The WGS observation input is a TSV with the columns ``CHROM``, ``POS``,
``REF``, ``ALT``, ``library``, ``tumor_depth`` and ``tumor_alt``. Depth and
ALT counts are jointly blank (unavailable) or nonnegative with ALT at most
depth. Exactly one row per key and library is required.

The audit is read-only. It emits no learned threshold, edits no calls or
labels and reaches no release decision. It is a same-donor exploratory
study.
"""

import argparse
import csv
import hashlib
import io
import json
import os
import platform
import tempfile
from collections import Counter
from pathlib import Path

SCHEMA = "wes_alt2_fd_tumor_recurrence.v1"
REFERENCE = "GRCh38"
GROUPS = ("retained_proxy", "highconf")
BANDS = ("le2", "ge3")
LIBRARIES = ("IL", "NS")
ALLELE_COLUMNS = ("CHROM", "POS", "REF", "ALT")
WGS_COLUMNS = (*ALLELE_COLUMNS, "library", "tumor_depth", "tumor_alt")
MIN_DEPTH = 20
MIN_ALT = 2
ZERO_DEPTH_STRATA = (("dp24", 24), ("dp59", 59))
STATES = ("both_reproduced", "one_reproduced_both_assessed",
          "one_reproduced_other_unassessed", "neither_both_assessed",
          "neither_unassessed")


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def read_bound(path, expected):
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
    if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt:
        raise ValueError(f"invalid canonical SNV {(chrom, position, ref, alt)}")
    return (chrom, position, ref, alt)


def nullable_count(value, label):
    """Parse a nonnegative decimal read count; a blank means unavailable."""
    if value == "":
        return None
    if not value.isascii() or not value.isdecimal():
        raise ValueError(f"expected a nonnegative decimal read count or a blank for {label}")
    return int(value)


def parse_geometry(payload):
    """Parse the FD tumor-geometry JSON into keyed group and band records."""
    geometry = json.loads(payload.decode("utf-8"))
    if not isinstance(geometry, dict):
        raise ValueError("expected a tumor geometry object")
    if geometry.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} tumor geometry")
    rows = geometry.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty tumor geometry row list")
    records = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected tumor geometry row objects")
        raw_key = row.get("key")
        if not isinstance(raw_key, list) or len(raw_key) != 4:
            raise ValueError("expected a four-element allele key")
        key = canonical_key(*raw_key)
        group = row.get("group")
        if group not in GROUPS:
            raise ValueError(f"unexpected tumor geometry group {group} for {key}")
        band = row.get("raw_alt_band")
        if band not in BANDS:
            raise ValueError(f"unexpected raw ALT band {band} for {key}")
        if key in records:
            raise ValueError(f"duplicate tumor geometry allele {key}")
        records[key] = {"group": group, "band": band}
    return records


def parse_wgs(payload):
    """Parse the WGS tumor observation table into one row per key and library."""
    reader = csv.reader(io.StringIO(payload.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if next(reader, None) != list(WGS_COLUMNS):
        raise ValueError("unexpected WGS tumor observation columns")
    rows = {}
    for line in reader:
        if len(line) != len(WGS_COLUMNS):
            raise ValueError("unexpected WGS tumor observation row width")
        position = line[1]
        if position.isascii() and position.isdecimal() and position == str(int(position)):
            position = int(position)
        key = canonical_key(line[0], position, line[2], line[3])
        library = line[4]
        if library not in LIBRARIES:
            raise ValueError(f"unexpected WGS library {library} for {key}")
        depth = nullable_count(line[5], f"{key} {library}")
        alt = nullable_count(line[6], f"{key} {library}")
        if (depth is None) != (alt is None):
            raise ValueError(f"WGS depth and ALT count must be jointly observed or jointly blank for {key}")
        if depth is not None and alt > depth:
            raise ValueError(f"invalid WGS tumor depth and ALT count for {key}")
        if key not in rows:
            rows[key] = {}
        if library in rows[key]:
            raise ValueError(f"duplicate WGS observation for {key} in {library}")
        rows[key][library] = (depth, alt)
    return rows


def assess(depth, alt):
    """Return (assessed, reproduced) for one library observation."""
    if depth is None:
        return False, False
    assessed = depth >= MIN_DEPTH
    return assessed, assessed and alt >= MIN_ALT


def recurrence_state(observations):
    """Combine both library observations into one exclusive recurrence state."""
    assessed, reproduced = zip(*(assess(*item) for item in observations.values()))
    if all(reproduced):
        return "both_reproduced"
    if any(reproduced):
        if all(assessed):
            return "one_reproduced_both_assessed"
        return "one_reproduced_other_unassessed"
    if all(assessed):
        return "neither_both_assessed"
    return "neither_unassessed"


def bilateral_zero(observations, minimum_depth):
    """True when both libraries observe zero ALT at or above the depth floor."""
    for library in LIBRARIES:
        depth, alt = observations[library]
        if depth is None or depth < minimum_depth or alt != 0:
            return False
    return True


def summarize(keys, observations):
    """Describe one group and band population."""
    states = Counter()
    reproduced_keys = []
    zeros = {label: [] for label, _ in ZERO_DEPTH_STRATA}
    zeros["any_depth"] = []
    per_library = {library: {"observed": 0, "unavailable": 0, "zero_depth": 0, "assessed": 0,
                             "reproduced": 0, "zero": 0, "zero_at_least_dp24": 0,
                             "zero_at_least_dp59": 0}
                    for library in LIBRARIES}
    sorted_keys = sorted(keys)
    for key in sorted_keys:
        observed = observations[key]
        state = recurrence_state(observed)
        states[state] += 1
        if state == "both_reproduced":
            reproduced_keys.append(list(key))
        for label, floor in ZERO_DEPTH_STRATA:
            if bilateral_zero(observed, floor):
                zeros[label].append(list(key))
        if bilateral_zero(observed, 1):
            zeros["any_depth"].append(list(key))
        for library in LIBRARIES:
            depth, alt = observed[library]
            counts = per_library[library]
            if depth is None:
                counts["unavailable"] += 1
                continue
            if depth == 0:
                counts["zero_depth"] += 1
                continue
            counts["observed"] += 1
            assessed, is_reproduced = assess(depth, alt)
            counts["assessed"] += int(assessed)
            counts["reproduced"] += int(is_reproduced)
            if alt == 0:
                counts["zero"] += 1
                counts["zero_at_least_dp24"] += int(depth >= 24)
                counts["zero_at_least_dp59"] += int(depth >= 59)
    summary = {
        "rows": len(keys),
        "keys": [list(key) for key in sorted_keys],
        "states": {state: states.get(state, 0) for state in STATES},
        "both_reproduced_keys": reproduced_keys,
        "both_zero_dp24_keys": zeros["dp24"],
        "both_zero_dp59_keys": zeros["dp59"],
        "both_zero_any_depth_keys": zeros["any_depth"],
        "per_library": per_library,
    }
    return summary


def build(args):
    geometry_payload, geometry_binding = read_bound(args.geometry, args.geometry_sha256)
    wgs_payload, wgs_binding = read_bound(args.wgs, args.wgs_sha256)
    records = parse_geometry(geometry_payload)
    observations = parse_wgs(wgs_payload)
    scoped = set(records)
    missing = scoped - set(observations)
    if missing:
        raise ValueError(f"WGS tumor observations are missing for {len(missing)} geometry alleles")
    extra = set(observations) - scoped
    if extra:
        raise ValueError(f"WGS tumor observations contain {len(extra)} alleles outside the geometry population")
    partial = sum(set(observations[key]) != set(LIBRARIES) for key in scoped)
    if partial:
        raise ValueError(f"WGS tumor observations lack a complete library pair for {partial} geometry alleles")
    groups = {}
    for group in GROUPS:
        group_keys = {key for key in scoped if records[key]["group"] == group}
        groups[group] = {}
        for band in BANDS:
            band_keys = {key for key in group_keys if records[key]["band"] == band}
            groups[group][band] = summarize(band_keys, observations)
        groups[group]["all"] = summarize(group_keys, observations)
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "cross-library tumor recurrence on full SEQC2 FD residual alleles",
        "study": "same-donor exploratory study; no label, threshold or release decision",
        "inputs": {"geometry": geometry_binding, "wgs": wgs_binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "libraries": list(LIBRARIES),
            "minimum_depth": MIN_DEPTH,
            "minimum_alt": MIN_ALT,
            "zero_depth_strata": {label: floor for label, floor in ZERO_DEPTH_STRATA},
            "groups": list(GROUPS),
            "bands": list(BANDS),
        },
        "geometry": {
            "rows": len(records),
            "groups": {group: sum(1 for row in records.values() if row["group"] == group)
                       for group in GROUPS},
            "bands": {band: sum(1 for row in records.values() if row["band"] == band)
                      for band in BANDS},
            "extra_fields_ignored": True,
        },
        "groups": groups,
        "totals": {
            "rows": len(scoped),
            "wgs_rows": sum(len(observations[key]) for key in observations),
            "states": {state: sum(groups[group]["all"]["states"][state] for group in GROUPS)
                       for state in STATES},
            "both_reproduced": sum(len(groups[group]["all"]["both_reproduced_keys"]) for group in GROUPS),
            "both_zero_dp24": sum(len(groups[group]["all"]["both_zero_dp24_keys"]) for group in GROUPS),
            "both_zero_dp59": sum(len(groups[group]["all"]["both_zero_dp59_keys"]) for group in GROUPS),
            "both_zero_any_depth": sum(len(groups[group]["all"]["both_zero_any_depth_keys"])
                                       for group in GROUPS),
        },
    }


def run(args):
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("recurrence output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".fd-tumor-recurrence-", dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("recurrence output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for option in ("geometry", "wgs", "outdir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    for option in ("geometry-sha256", "wgs-sha256"):
        parser.add_argument(f"--{option}", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError, csv.Error) as error:
        parser.exit(2, f"FD tumor recurrence audit failed: {error}\n")


if __name__ == "__main__":
    main()
