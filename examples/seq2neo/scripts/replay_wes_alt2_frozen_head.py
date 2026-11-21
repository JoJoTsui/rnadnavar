#!/usr/bin/env python3
"""Replay a frozen constrained head on authenticated SEQC2 FD panel evidence."""

import argparse
import csv
import io
import json
import math
import os
import platform
import tempfile
from dataclasses import dataclass
from pathlib import Path

import torch
from replay_wes_alt2_normal_coverage import ALLELE_COLUMNS, canonical_key, read_bound

MODES = ("dna", "dna_rna")
FLAGS = ("highconf_truth", "other_truth", "dna_called", "dna_rna_called",
         "dna_discovered", "dna_rna_discovered")
COUNTS = ("tumor_before_alt", "tumor_after_alt", "normal_depth", "normal_alt")
COLUMNS = (*ALLELE_COLUMNS, *FLAGS, *COUNTS)
NULL_NORMAL_FRACTION = 0.01


@dataclass(frozen=True)
class Observation:
    highconf: bool
    other: bool
    dna_called: bool
    dna_rna_called: bool
    dna_discovered: bool
    dna_rna_discovered: bool
    before: int | None
    after: int | None
    normal_depth: int | None
    normal_alt: int | None


def nullable_count(value):
    if value == "":
        return None
    if not value.isascii() or not value.isdecimal():
        raise ValueError("expected a nonnegative decimal read count or a blank")
    return int(value)


def observations(payload):
    reader = csv.reader(io.StringIO(payload.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if next(reader, None) != list(COLUMNS):
        raise ValueError("unexpected FD evidence columns")
    rows = {}
    for line in reader:
        if len(line) != len(COLUMNS):
            raise ValueError("unexpected FD evidence row width")
        key = canonical_key(*line[:4])
        if key in rows:
            raise ValueError(f"duplicate canonical SNV {key}")
        flags = line[4:10]
        if any(value not in ("0", "1") for value in flags):
            raise ValueError(f"expected binary truth, discovery and call flags for {key}")
        row = Observation(*(value == "1" for value in flags), *map(nullable_count, line[10:]))
        if row.highconf and row.other:
            raise ValueError(f"contradictory truth tiers for {key}")
        if any(getattr(row, f"{mode}_called") and not getattr(row, f"{mode}_discovered") for mode in MODES):
            raise ValueError(f"called allele lacks native discovery for {key}")
        if (row.before is None) != (row.after is None) or (row.normal_depth is None) != (row.normal_alt is None):
            raise ValueError(f"read count pairs must be jointly observed or jointly blank for {key}")
        if row.normal_depth is not None and (row.normal_depth == 0 or row.normal_alt > row.normal_depth):
            raise ValueError(f"invalid normal depth and ALT count for {key}")
        rows[key] = row
    if not any(row.highconf for row in rows.values()):
        raise ValueError("FD evidence must contain a HighConf truth denominator")
    return rows


def frozen_head(payload):
    artifact = json.loads(payload)
    vectors = []
    for name in ("coef", "mean", "scale"):
        vector = artifact[name]
        if not isinstance(vector, list) or len(vector) != 3:
            raise ValueError(f"expected three frozen head values for {name}")
        vectors.append(vector)
    coef, mean, scale = vectors
    bias, threshold = artifact["bias"], artifact["threshold"]
    if any(type(value) not in (int, float) or not math.isfinite(value)
           for value in (*coef, *mean, *scale, bias, threshold)):
        raise ValueError("expected finite numeric frozen head parameters")
    if coef[2] > 0 or mean[2] != 0 or any(value <= 0 for value in scale):
        raise ValueError("expected scaled features and a neutral, non-positive normal penalty")
    return coef, mean, scale, bias, threshold


def features(row):
    normal_evidence = 0.0
    alt, depth = row.normal_alt or 0, row.normal_depth or 0
    fraction = alt / depth if depth else 0.0
    if fraction > NULL_NORMAL_FRACTION:
        normal_evidence = alt * math.log(fraction / NULL_NORMAL_FRACTION)
        if alt < depth:
            normal_evidence += (depth - alt) * math.log((1 - fraction) / (1 - NULL_NORMAL_FRACTION))
    return math.log1p(row.before), math.log1p(row.after), math.log1p(normal_evidence)


def replay(rows, parameters):
    truth = {key for key, row in rows.items() if row.highconf}
    other = {key for key, row in rows.items() if row.other}
    target = {key for key, row in rows.items() if row.after == 2}
    unknown = {key for key, row in rows.items() if row.after is None}
    normal_unknown = {key for key, row in rows.items() if row.normal_depth is None}
    native_veto = {key for key, row in rows.items() if row.normal_depth is not None
                   and row.normal_depth >= 20 and row.normal_alt >= 2}
    coef, mean, scale, bias, threshold = parameters
    head_veto = set()
    if target:
        keys = sorted(target)
        tensor = torch.tensor([features(rows[key]) for key in keys], dtype=torch.float64)
        w, location, spread = (torch.tensor(v, dtype=torch.float64) for v in (coef, mean, scale))
        logits = (((tensor - location) / spread) * w).sum(dim=1) + bias
        if not torch.isfinite(logits).all():
            raise ValueError("nonfinite frozen head scores")
        head_veto = {key for key, score in zip(keys, logits.tolist(), strict=True) if score < threshold}

    def metrics(kept, eligible):
        return {"tp": len(kept & truth & eligible), "fp": len((kept & eligible) - truth - other),
                "fn": len((truth & eligible) - kept), "indeterminate": len(kept & other & eligible)}

    modes = {}
    for mode in MODES:
        calls = {key for key, row in rows.items() if getattr(row, f"{mode}_called")}
        candidates = {key for key, row in rows.items() if getattr(row, f"{mode}_discovered")}
        arms = {}
        for name, veto in (("baseline", set()), ("native_normal", native_veto),
                           ("constrained_corrected_alt2_only", head_veto)):
            removed = calls & veto
            kept = calls - removed
            arms[name] = {"all": metrics(kept, rows.keys()), "corrected_alt2": metrics(kept, target),
                          "lost_truth": sorted(removed & truth), "removed_fp": sorted(removed - truth - other),
                          "removed_indeterminate": sorted(removed & other)}
        comparator = arms["native_normal"]["corrected_alt2"]["fp"]
        constrained = arms["constrained_corrected_alt2_only"]
        improvement = comparator - constrained["corrected_alt2"]["fp"]
        modes[mode] = {**arms, "candidate_missing_truth": sorted(truth - candidates),
                       "candidate_missing_corrected_alt2_truth": sorted((truth & target) - candidates),
                       "tumor_unobserved_truth": sorted(truth & unknown),
                       "normal_unobserved_corrected_alt2_calls": len(calls & target & normal_unknown),
                       "corrected_alt2_fp_reduction": improvement,
                       "corrected_alt2_fp_reduction_fraction": improvement / comparator if comparator else None,
                       "technical_pass": bool(calls & truth) and not constrained["lost_truth"] and improvement > 0}
    return {"modes": modes, "technical_pass": all(arm["technical_pass"] for arm in modes.values()),
            "truth_denominators": {"all": len(truth), "corrected_alt2": len(truth & target),
                                   "tumor_unobserved": len(truth & unknown)},
            "evidence_rows": len(rows)}


def run(args):
    out = args.outdir.absolute()
    if out.exists() or out.is_symlink():
        raise ValueError("output directory must be fresh")
    evidence, evidence_binding = read_bound(args.evidence, {"sha256": args.evidence_sha256})
    head, head_binding = read_bound(args.head, {"sha256": args.head_sha256})
    score = replay(observations(evidence), frozen_head(head))
    result = {"schema": "wes_alt2_frozen_head_fd_replay.v1", "reference": "GRCh38",
              "scope": "SEQC2 FD panel technical transfer with shared same-donor RNA",
              "production_qualified": False, "inputs": {"evidence": evidence_binding, "head": head_binding},
              "implementation": read_bound(Path(__file__))[1],
              "runtime": {"python": platform.python_version(), "torch": torch.__version__, "dtype": "float64"},
              "policy": {"corrected_tumor_alt": 2, "normal_null_fraction": NULL_NORMAL_FRACTION,
                         "native_minimum_normal_depth": 20, "native_minimum_normal_alt": 2,
                         "keep_at_threshold": True}, **score}
    with tempfile.TemporaryDirectory(prefix=".fd-replay-", dir=out.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        report = stage / "report.json"
        report.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        if out.exists() or out.is_symlink():
            raise ValueError("output directory must be fresh")
        os.rename(stage, out)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for arg in ("evidence", "head", "outdir"):
        parser.add_argument(f"--{arg}", type=Path, required=True)
    for arg in ("evidence-sha256", "head-sha256"):
        parser.add_argument(f"--{arg}", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError, csv.Error) as error:
        parser.exit(2, f"FD head replay failed: {error}\n")


if __name__ == "__main__":
    main()
