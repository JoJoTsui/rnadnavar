#!/usr/bin/env python3
"""Audit normal evidence for full FD corrected-ALT2 residuals.

The audit binds the frozen full FD evidence table, the paired full FD
evaluation report and a checksum-bound WGS normal observation table, then
reconciles the corrected-ALT2 counts, partitions the residual population
into removed proxies, retained proxies and retained HighConf truth, and
pairs every included allele with its FD normal state and its WGS state in
both SEQC2 normals (IL and NS).

The audit is read-only. It changes no weights, calls or labels, and it
produces no independent calibration or production release.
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

SCHEMA = "wes_alt2_full_fd_alt2_residual_audit.v1"
REFERENCE = "GRCh38"
MODES = ("dna", "dna_rna")
LIBRARIES = ("IL", "NS")
ALLELE_COLUMNS = ("CHROM", "POS", "REF", "ALT")
FLAGS = ("highconf_truth", "other_truth", "dna_called", "dna_rna_called",
         "dna_discovered", "dna_rna_discovered")
COUNTS = ("tumor_before_alt", "tumor_after_alt", "normal_depth", "normal_alt")
# Frozen FD evidence header; mirrors replay_wes_alt2_frozen_head.COLUMNS.
COLUMNS = (*ALLELE_COLUMNS, *FLAGS, *COUNTS)
WGS_COLUMNS = (*ALLELE_COLUMNS, "library", "normal_depth", "normal_alt")
CORRECTED_TUMOR_ALT = 2
MIN_DEPTH = 20
MIN_ALT = 2
FD_STATES = ("unobserved", "shallow_zero", "shallow_positive", "covered_zero", "covered_positive")
WGS_STATES = ("both_flagged", "one_flagged_with_both_assessed", "one_flagged_with_other_unassessed",
              "both_assessed_with_neither_flagged", "unassessed_with_neither_flagged")
TIERS = ("removed_proxy", "retained_proxy", "highconf")


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def read_bound(path, expected):
    payload = Path(path).read_bytes()
    sha256 = digest(payload)
    if sha256 != expected:
        raise ValueError(f"checksum mismatch for {path}")
    return payload, {"path": str(path), "size": len(payload), "sha256": sha256}


def canonical_key(chrom, position, ref, alt):
    pos = int(position) if isinstance(position, str) and position.isascii() and position.isdecimal() else position
    if (not isinstance(chrom, str) or not chrom or type(pos) is not int or pos < 1
            or (isinstance(position, str) and position != str(pos))
            or ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt):
        raise ValueError(f"invalid canonical SNV {(chrom, position, ref, alt)}")
    return chrom, pos, ref, alt


def nullable_count(value):
    if value == "":
        return None
    if not value.isascii() or not value.isdecimal():
        raise ValueError("expected a nonnegative decimal read count or a blank")
    return int(value)


def parse_evidence(payload):
    reader = csv.reader(io.StringIO(payload.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if next(reader, None) != list(COLUMNS):
        raise ValueError("unexpected FD evidence columns")
    rows = {}
    for line in reader:
        if len(line) != len(COLUMNS):
            raise ValueError("unexpected FD evidence row width")
        key = canonical_key(line[0], line[1], line[2], line[3])
        if key in rows:
            raise ValueError(f"duplicate canonical SNV {key}")
        if any(value not in ("0", "1") for value in line[4:10]):
            raise ValueError(f"expected binary truth, discovery and call flags for {key}")
        highconf, other = line[4] == "1", line[5] == "1"
        called = {mode: line[6 + index] == "1" for index, mode in enumerate(MODES)}
        discovered = {mode: line[8 + index] == "1" for index, mode in enumerate(MODES)}
        before, after, depth, alt = (nullable_count(value) for value in line[10:14])
        if highconf and other:
            raise ValueError(f"contradictory truth tiers for {key}")
        if any(called[mode] and not discovered[mode] for mode in MODES):
            raise ValueError(f"called allele lacks native discovery for {key}")
        if (before is None) != (after is None) or (depth is None) != (alt is None):
            raise ValueError(f"read count pairs must be jointly observed or jointly blank for {key}")
        if depth is not None and (depth == 0 or alt > depth):
            raise ValueError(f"invalid normal depth and ALT count for {key}")
        rows[key] = {"highconf": highconf, "other": other, "called": called,
                     "before": before, "after": after, "depth": depth, "alt": alt}
    if not rows:
        raise ValueError("FD evidence is empty")
    return rows


def parse_wgs(payload):
    reader = csv.reader(io.StringIO(payload.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if next(reader, None) != list(WGS_COLUMNS):
        raise ValueError("unexpected WGS observation columns")
    rows = {}
    for line in reader:
        if len(line) != len(WGS_COLUMNS):
            raise ValueError("unexpected WGS observation row width")
        key = canonical_key(line[0], line[1], line[2], line[3])
        library = line[4]
        if library not in LIBRARIES:
            raise ValueError(f"unexpected WGS library {library} for {key}")
        depth, alt = nullable_count(line[5]), nullable_count(line[6])
        if (depth is None) != (alt is None):
            raise ValueError(f"WGS depth and ALT count must be jointly observed or jointly blank for {key}")
        if depth is not None and (depth < 0 or alt > depth):
            raise ValueError(f"invalid WGS depth and ALT count for {key}")
        if key not in rows:
            rows[key] = {}
        if library in rows[key]:
            raise ValueError(f"duplicate WGS observation for {key} in {library}")
        rows[key][library] = (depth, alt)
    return rows


def fd_state(depth, alt):
    if depth is None:
        return "unobserved"
    coverage = "shallow" if depth < MIN_DEPTH else "covered"
    support = "positive" if alt else "zero"
    return f"{coverage}_{support}"


def wgs_status(observations):
    """Combine both library observations into one exclusive WGS status."""
    assessed = [alt for depth, alt in observations.values() if depth is not None and depth >= MIN_DEPTH]
    flagged = sum(alt >= MIN_ALT for alt in assessed)
    if flagged == 2:
        return "both_flagged"
    if flagged == 1:
        return ("one_flagged_with_both_assessed" if len(assessed) == 2
                else "one_flagged_with_other_unassessed")
    if len(assessed) == 2:
        return "both_assessed_with_neither_flagged"
    return "unassessed_with_neither_flagged"


def report_keys(values, label):
    keys = []
    for item in values:
        if not isinstance(item, (list, tuple)) or len(item) != 4:
            raise ValueError(f"expected exact allele lists for {label}")
        keys.append(canonical_key(*item))
    if len(set(keys)) != len(keys):
        raise ValueError(f"duplicate exact allele in {label}")
    return set(keys)


def load_report(payload):
    report = json.loads(payload.decode("utf-8"))
    if not isinstance(report, dict):
        raise ValueError("expected a full FD evaluation report object")
    if report.get("reference") != REFERENCE:
        raise ValueError("expected a GRCh38 full FD evaluation report")
    if report.get("schema") != "wes_alt2_full_fd_replay.v1":
        raise ValueError("unexpected full FD evaluation report schema")
    evidence = report["outputs"]["evidence.tsv"]
    if not isinstance(evidence, dict) or "sha256" not in evidence:
        raise ValueError("full FD evaluation report lacks the bound evidence digest")
    if report.get("evidence_rows") != evidence.get("rows"):
        raise ValueError("full FD evaluation report evidence rows disagree with its output record")
    modes = report.get("modes")
    if not isinstance(modes, dict) or set(modes) != set(MODES):
        raise ValueError("full FD evaluation report lacks both frozen FD modes")
    for mode in MODES:
        arms = modes[mode]
        for arm in ("baseline", "constrained_corrected_alt2_only"):
            counts = arms[arm]["corrected_alt2"]
            if not all(type(counts[field]) is int and counts[field] >= 0 for field in ("tp", "fp", "indeterminate")):
                raise ValueError(f"full FD evaluation report lacks corrected-ALT2 counts for {mode} {arm}")
        for field in ("removed_fp", "lost_truth", "removed_indeterminate"):
            if not isinstance(arms["constrained_corrected_alt2_only"].get(field), list):
                raise ValueError(f"full FD evaluation report lacks {field} for {mode}")
    return report


def reconcile(report, rows):
    """Rebuild the corrected-ALT2 counts per mode from the evidence and compare with the report."""
    truth = {key for key, row in rows.items() if row["highconf"]}
    other = {key for key, row in rows.items() if row["other"]}
    target = {key for key, row in rows.items() if row["after"] == CORRECTED_TUMOR_ALT}
    modes = {}
    for mode in MODES:
        calls = {key for key, row in rows.items() if row["called"][mode]}
        baseline_tp = calls & truth & target
        baseline_fp = (calls & target) - truth - other
        baseline_indeterminate = calls & other & target
        removed_fp = report_keys(report["modes"][mode]["constrained_corrected_alt2_only"]["removed_fp"],
                                 f"{mode} removed_fp")
        lost_truth = report_keys(report["modes"][mode]["constrained_corrected_alt2_only"]["lost_truth"],
                                 f"{mode} lost_truth")
        removed_indeterminate = report_keys(
            report["modes"][mode]["constrained_corrected_alt2_only"]["removed_indeterminate"],
            f"{mode} removed_indeterminate")
        if not (removed_fp <= baseline_fp and lost_truth <= baseline_tp
                and removed_indeterminate <= baseline_indeterminate):
            raise ValueError(f"{mode} constrained removals are outside the corresponding corrected-ALT2 baseline tiers")
        constrained_tp = baseline_tp - lost_truth
        constrained_fp = baseline_fp - removed_fp
        constrained_indeterminate = baseline_indeterminate - removed_indeterminate
        reported_baseline = report["modes"][mode]["baseline"]["corrected_alt2"]
        reported_constrained = report["modes"][mode]["constrained_corrected_alt2_only"]["corrected_alt2"]
        recomputed = {"baseline": {"tp": len(baseline_tp), "fp": len(baseline_fp),
                                   "indeterminate": len(baseline_indeterminate)},
                      "constrained_corrected_alt2_only": {"tp": len(constrained_tp), "fp": len(constrained_fp),
                                                          "indeterminate": len(constrained_indeterminate)}}
        reported = {"baseline": {field: reported_baseline[field] for field in ("tp", "fp", "indeterminate")},
                    "constrained_corrected_alt2_only": {field: reported_constrained[field]
                                                        for field in ("tp", "fp", "indeterminate")}}
        if recomputed != reported:
            raise ValueError(f"{mode} corrected-ALT2 counts disagree with the full FD evaluation report")
        modes[mode] = {"calls": calls, "removed_fp": removed_fp, "lost_truth": lost_truth,
                       "removed_indeterminate": removed_indeterminate,
                       "recomputed": recomputed, "reported": reported}
    shared = modes["dna"]["calls"] & modes["dna_rna"]["calls"]
    removed = {mode: modes[mode]["removed_fp"] | modes[mode]["lost_truth"] | modes[mode]["removed_indeterminate"]
               for mode in MODES}
    for key in sorted(shared & target):
        if (key in removed["dna"]) != (key in removed["dna_rna"]):
            raise ValueError(f"contradictory shared head dispositions for {key}")
    return modes, truth, other, target, len(shared)


def scope_keys(modes, target, mode):
    if mode == "union":
        return (modes["dna"]["calls"] | modes["dna_rna"]["calls"]) & target
    return modes[mode]["calls"] & target


def tier_keys(keys, modes, truth, other, mode):
    removed_fp = modes["dna"]["removed_fp"] | modes["dna_rna"]["removed_fp"]
    lost_truth = modes["dna"]["lost_truth"] | modes["dna_rna"]["lost_truth"]
    if mode in modes:
        removed_fp, lost_truth = modes[mode]["removed_fp"], modes[mode]["lost_truth"]
    proxies = keys - truth - other
    return {"removed_proxy": proxies & removed_fp,
            "retained_proxy": proxies - removed_fp,
            "highconf": (keys & truth) - lost_truth}


def describe(keys, rows, wgs):
    fd_states = Counter()
    wgs_states = Counter()
    paired = Counter()
    both_flagged = []
    for key in sorted(keys):
        row = rows[key]
        state = fd_state(row["depth"], row["alt"])
        status = wgs_status(wgs[key])
        fd_states[state] += 1
        wgs_states[status] += 1
        paired[f"{state}|{status}"] += 1
        if status == "both_flagged":
            both_flagged.append(list(key))
    return {"rows": len(keys),
            "keys": [list(key) for key in sorted(keys)],
            "fd_states": {state: fd_states.get(state, 0) for state in FD_STATES},
            "wgs_states": {status: wgs_states.get(status, 0) for status in WGS_STATES},
            "paired_counts": dict(sorted(paired.items())),
            "both_flagged_keys": both_flagged}


def build(args):
    evidence_payload, evidence_binding = read_bound(args.evidence, args.evidence_sha256)
    report_payload, report_binding = read_bound(args.report, args.report_sha256)
    wgs_payload, wgs_binding = read_bound(args.wgs, args.wgs_sha256)
    report = load_report(report_payload)
    if report["outputs"]["evidence.tsv"]["sha256"] != evidence_binding["sha256"]:
        raise ValueError("full FD evidence table differs from the bound evaluation report")
    rows = parse_evidence(evidence_payload)
    if report["evidence_rows"] != len(rows):
        raise ValueError("full FD evidence rows disagree with the bound evaluation report")
    wgs = parse_wgs(wgs_payload)
    modes, truth, other, target, shared = reconcile(report, rows)
    scopes = {}
    union = scope_keys(modes, target, "union")
    union_tiers = tier_keys(union, modes, truth, other, "union")
    audited = set().union(*union_tiers.values())
    missing = audited - wgs.keys()
    if missing:
        raise ValueError(f"WGS observations are missing for {len(missing)} included alleles")
    extra = wgs.keys() - audited
    if extra:
        raise ValueError(f"WGS observations contain {len(extra)} alleles outside the audited population")
    partial = sum(set(wgs[key]) != set(LIBRARIES) for key in audited)
    if partial:
        raise ValueError(f"WGS observations lack a complete library pair for {partial} included alleles")
    for name in ("union", "dna", "dna_rna"):
        keys = scope_keys(modes, target, name)
        tiers = tier_keys(keys, modes, truth, other, name)
        described = {tier: describe(tiers[tier], rows, wgs) for tier in TIERS}
        scopes[name] = {"rows": len(keys),
                        "analyzed_rows": sum(described[tier]["rows"] for tier in TIERS),
                        "excluded_other_tier_rows": len(keys & other),
                        **described}
    excluded = {}
    for mode in MODES:
        keys = scope_keys(modes, target, mode)
        other_keys = sorted(keys & other)
        excluded[mode] = {"rows": len(other_keys), "keys": [list(key) for key in other_keys],
                          "reason": "other publisher truth tiers are excluded from case/control analysis"}
    result = {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "evidence_rows": len(rows),
        "scope": "full SEQC2 FD corrected-ALT2 residual normal-evidence audit",
        "production_qualified": False,
        "reads_changed": False,
        "labels_changed": False,
        "independent_calibration": False,
        "inputs": {"evidence": evidence_binding, "report": report_binding, "wgs": wgs_binding},
        "outputs": {"evidence.tsv": {"sha256": evidence_binding["sha256"], "rows": len(rows)},
                    "report.json": {"sha256": report_binding["sha256"]},
                    "wgs.tsv": {"sha256": wgs_binding["sha256"],
                               "rows": sum(len(observations) for observations in wgs.values())}},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {"corrected_tumor_alt": CORRECTED_TUMOR_ALT, "minimum_depth": MIN_DEPTH,
                   "minimum_alt": MIN_ALT, "wgs_libraries": list(LIBRARIES)},
        "reconciliation": {
            mode: {"reported": modes[mode]["reported"], "recomputed": modes[mode]["recomputed"],
                   "removed_fp_rows": len(modes[mode]["removed_fp"]),
                   "removed_fp_keys": [list(key) for key in sorted(modes[mode]["removed_fp"])],
                   "lost_truth_rows": len(modes[mode]["lost_truth"]),
                   "lost_truth_keys": [list(key) for key in sorted(modes[mode]["lost_truth"])],
                   "counts_match": True}
            for mode in MODES},
        "shared_calls": {"rows": shared, "dispositions_consistent": True},
        "other_tier_excluded": excluded,
        "scopes": scopes,
    }
    return result


def run(args):
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("audit output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".fd-residual-audit-", dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("audit output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for option in ("evidence", "report", "wgs", "outdir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    for option in ("evidence-sha256", "report-sha256", "wgs-sha256"):
        parser.add_argument(f"--{option}", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError, csv.Error) as error:
        parser.exit(2, f"full FD residual audit failed: {error}\n")


if __name__ == "__main__":
    main()
