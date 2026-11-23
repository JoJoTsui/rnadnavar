#!/usr/bin/env python3
"""Audit exact two-ALT template opportunity within fixed WES libraries."""

import argparse
import json
from math import comb, fsum
import os
from pathlib import Path
import platform
import tempfile

import audit_wes_alt2_cohort_low_support as cohort


DEPTHS = range(20, 30)
MIN_NORMAL_DEPTH = 20
PANELS = {"LL", "IL"}
CHROMOSOMES = {f"chr{n}" for n in range(1, 23)}
COUNT_FIELDS = {"tumor_depth", "tumor_alt", "normal_depth", "normal_alt"}


def parse_ledger(data):
    ledger = json.loads(data, object_pairs_hook=cohort.unique_fields)
    if (not isinstance(ledger, dict) or ledger.keys() != {"reference", "panels"}
            or ledger["reference"] != "GRCh38" or not isinstance(ledger["panels"], list)):
        raise ValueError("expected a GRCh38 ledger with LL and IL panels")
    panels = {}
    for panel in ledger["panels"]:
        if (not isinstance(panel, dict) or panel.keys() != {"panel", "rows"}
                or not isinstance(panel["panel"], str) or panel["panel"] not in PANELS
                or panel["panel"] in panels or not isinstance(panel["rows"], list)
                or not panel["rows"]):
            raise ValueError("expected one nonempty panel each for LL and IL")
        name = panel["panel"]
        rows = {}
        for row in panel["rows"]:
            if not isinstance(row, dict) or row.keys() != COUNT_FIELDS | {"key"}:
                raise ValueError(f"unexpected template row fields in {name}")
            key = cohort.parse_key(row["key"], name)
            if key[0] not in CHROMOSOMES or key in rows:
                raise ValueError(f"invalid or duplicate autosomal key in {name}: {key!r}")
            counts = {field: row[field] for field in COUNT_FIELDS}
            if any(type(value) is not int or value < 0 for value in counts.values()):
                raise ValueError(f"expected nonnegative integer counts for {key!r}")
            if row["tumor_alt"] > row["tumor_depth"] or row["normal_alt"] > row["normal_depth"]:
                raise ValueError(f"ALT templates exceed depth for {key!r}")
            rows[key] = counts
        panels[name] = rows
    if panels.keys() != PANELS:
        raise ValueError("expected exactly LL and IL")
    return panels


def draw_outcome(counts, depth):
    tumor_depth = counts["tumor_depth"]
    alt = counts["tumor_alt"]
    nonalt = tumor_depth - alt
    if counts["normal_depth"] < MIN_NORMAL_DEPTH:
        reason = "normal_depth_below_20"
    elif counts["normal_alt"]:
        reason = "normal_alt_observed"
    elif tumor_depth < depth:
        reason = "tumor_depth_below_draw"
    elif alt < 2:
        reason = "tumor_alt_below_two"
    elif nonalt < depth - 2:
        reason = "tumor_nonalt_below_draw"
    else:
        return {"numerator": comb(alt, 2) * comb(nonalt, depth - 2),
                "denominator": comb(tumor_depth, depth), "reason": None}
    return {"numerator": 0, "denominator": 1, "reason": reason}


def audit_panel(rows):
    ordered = sorted(rows, key=lambda key: (int(key[0][3:]), *key[1:]))
    results = [{"key": key, **rows[key], "draws": {
        str(depth): draw_outcome(rows[key], depth) for depth in DEPTHS
    }} for key in ordered]
    totals = {}
    for depth in map(str, DEPTHS):
        draws = [row["draws"][depth] for row in results]
        totals[depth] = {
            "positive_sites": sum(draw["numerator"] > 0 for draw in draws),
            "expected_count": fsum(draw["numerator"] / draw["denominator"] for draw in draws),
        }
    return {"denominator": len(rows), "depths": totals, "rows": results}


def run(args):
    destination = args.outdir / "report.json"
    if os.path.lexists(destination):
        raise ValueError("output report already exists")
    raw, binding = cohort.read_bound(args.ledger, args.ledger_sha256)
    panels = parse_ledger(raw)
    report = {
        "schema": "wes_library_thinning.v1",
        "reference": "GRCh38",
        "scope": "site-wise physical template subsampling opportunity",
        "policy": {"tumor_draw_depths": list(DEPTHS), "normal_minimum_depth": MIN_NORMAL_DEPTH,
                   "normal_alt": 0, "tumor_alt": 2},
        "inputs": {"ledger": binding},
        "implementation": {
            "script_sha256": cohort.digest(Path(__file__).read_bytes()),
            "shared_helper_sha256": cohort.digest(Path(cohort.__file__).read_bytes()),
        },
        "runtime": {"python": platform.python_version()},
        "shared_keys": len(panels["LL"].keys() & panels["IL"].keys()),
        "panels": {name: audit_panel(rows) for name, rows in panels.items()},
        "training_authorized": False,
        "labels_admitted": 0,
    }
    args.outdir.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".library-thinning-", dir=args.outdir) as staging:
        temp = Path(staging) / "report.json"
        temp.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
                        encoding="utf-8")
        # Publish atomically without replacing a report written by another invocation.
        os.link(temp, destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", required=True, type=Path)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", required=True, type=Path)
    try:
        run(parser.parse_args())
    except (ValueError, OSError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
