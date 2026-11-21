#!/usr/bin/env python3
"""Project v3.5 historical WES screen yields after patient-level holdout."""

import argparse
import csv
import io
import json
import math
import os
import platform
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from replay_wes_alt2_normal_coverage import read_bound

INPUTS = ("screen", "train-pool", "reserved-pool", "patient-manifest", "handoff")
BANDS = ("EVO_ALT2_5_12", "EVO_ALT2_secondary")
CAPS = {"no_cap": None, "5k/2.5k": (5000, 2500), "10k/5k": (10000, 5000), "20k/10k": (20000, 10000)}
ROW_CLASSES = {"total", "primary", "sensitivity", "excluded_normal", "excluded_gnomad",
               "excluded_rna", "excluded_cosmic"}
HISTORICAL_REFERENCE_ROWS = 11_629_779
TARGET = Fraction(1, 10)
ILLUSTRATIVE_FACTOR = Fraction(8, 5)


def unique_json(pairs):
    document = {}
    for key, value in pairs:
        if key in document:
            raise ValueError(f"duplicate JSON identifier {key}")
        document[key] = value
    return document


def pool(raw, role):
    doc = json.loads(raw, object_pairs_hook=unique_json)
    if doc["schema_version"] != 1 or doc["training_approved"] is not False:
        raise ValueError(f"{role} input does not match the frozen planning pool schema")
    aliases = set()
    for row in doc["samples"]:
        alias = row["sample_id"]
        if not isinstance(alias, str) or not alias or alias in aliases or row["sample_pool"] != role:
            raise ValueError(f"duplicate, invalid, or misplaced alias in the {role} pool")
        aliases.add(alias)
    if not aliases:
        raise ValueError(f"{role} pool is empty")
    return aliases


def people(raw):
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if reader.fieldnames is None or not {"sample_id", "project_id", "patient_id"} <= set(reader.fieldnames):
        raise ValueError("patient manifest lacks sample, project and patient fields")
    result = {}
    for row in reader:
        alias, project, patient = (row[name] for name in ("sample_id", "project_id", "patient_id"))
        if not alias or not project or not patient or not alias.startswith(project + "_"):
            raise ValueError("unresolved patient or inconsistent project ownership in patient manifest")
        if alias in result:
            raise ValueError(f"duplicate alias in patient manifest: {alias}")
        result[alias] = project, patient
    return result


def screen_counts(raw, aliases, identity):
    doc = json.loads(raw, object_pairs_hook=unique_json)
    if doc["schema"] != "dataset_v3_4_trial.cohort_yield.v1":
        raise ValueError("unexpected frozen screen schema")
    samples, projects = {}, defaultdict(list)
    for alias, row in doc["samples"].items():
        if alias not in aliases:
            raise ValueError(f"screened alias has no training roster project ownership: {alias}")
        tiers = {}
        for band in BANDS:
            values = row[band]
            if (set(values) - ROW_CLASSES or "total" not in values
                    or any(type(value) is not int or value < 0 for value in values.values())
                    or values["total"] != sum(value for key, value in values.items() if key != "total")):
                raise ValueError(f"invalid screen stratum arithmetic: {alias}/{band}")
            tiers[band] = {field: values.get(field, 0) for field in ("primary", "sensitivity")}
        primary = sum(entry["primary"] for entry in tiers.values())
        sensitivity = sum(entry["sensitivity"] for entry in tiers.values())
        if row["sample"] != {"primary": primary, "sensitivity": sensitivity,
                             "total_if_sensitivity_included": primary + sensitivity}:
            raise ValueError(f"inconsistent screen alias arithmetic: {alias}")
        project, patient = identity[alias]
        samples[alias] = {"project": project, "patient": patient, "bands": tiers,
                          "primary": primary, "sensitivity": sensitivity}
        projects[project].append((primary, sensitivity))
    if not samples or set(doc["project"]) != set(projects):
        raise ValueError("frozen screen project ownership differs from the training roster")
    for project, counts in projects.items():
        row = doc["project"][project]
        n = len(counts)
        primary = sum(item[0] for item in counts) / n
        sensitivity = sum(item[1] for item in counts) / n
        if (row["n"] != n or any(not math.isclose(row[key], expected, rel_tol=1e-12)
                                 for key, expected in (("primary", primary), ("sensitivity", sensitivity),
                                                       ("total", primary + sensitivity)))):
            raise ValueError(f"frozen project screen accounting differs: {project}")
    return samples


def held_handoff(raw):
    receipt = json.loads(raw, object_pairs_hook=unique_json)
    selected = {"independent_positives.tsv.gz": 0, "weak_negatives.tsv.gz": 0}
    if (receipt["schema"] != "wes_alt2_handoff_receipt.v1" or receipt["run_class"] != "pilot"
            or receipt["reference"]["build"] != "GRCh38" or receipt["state"] != "hold"
            or receipt["training_approved"] is not False or receipt["selected_rows"] != selected
            or any(type(count) is not int for count in receipt["selected_rows"].values())
            or any(receipt[name] is not None for name in ("planned_negative_visits", "planned_optimizer_steps"))):
        raise ValueError("projection requires the held handoff with zero admissions and no planned schedule")
    return {name: receipt[name] for name in ("schema", "state", "training_approved", "selected_rows", "reasons",
                                             "planned_negative_visits", "planned_optimizer_steps")}


def split_roster(train, reserved, identity):
    if not train.isdisjoint(reserved) or not (train | reserved) <= identity.keys():
        raise ValueError("pool aliases are ambiguous or lack biological patient identities")
    held = {identity[alias][1] for alias in reserved}
    eligible = {alias for alias in train if identity[alias][1] not in held}
    projects = Counter(identity[alias][0] for alias in eligible)

    def counts(aliases):
        return {"aliases": len(aliases), "patients": len({identity[alias][1] for alias in aliases})}

    split = {"before": counts(train), "after": counts(eligible), "reserved": counts(reserved),
             "excluded_aliases": sorted(train - eligible),
             "excluded_patients": sorted({identity[alias][1] for alias in train - eligible}),
             "eligible_alias_roster_by_project": dict(projects)}
    return eligible, projects, split


def project_rows(observed, projects):
    estimates, missing = {}, []
    total = Fraction(0)
    for project, size in sorted(projects.items()):
        counts = [row["primary_rows"] for row in observed.values() if row["project"] == project]
        projected = Fraction(sum(counts) * size, len(counts)) if counts else None
        estimates[project] = {"eligible_screened_aliases": len(counts), "eligible_roster_aliases": size,
                              "observed_primary_rows": sum(counts),
                              "mean_primary_rows_per_screened_alias": sum(counts) / len(counts) if counts else None,
                              "projected_primary_rows": float(projected) if projected is not None else None}
        if projected is None:
            missing.append(project)
        else:
            total += projected
    return total if projects and not missing else None, missing, estimates


def exposure(projected):
    anchor = HISTORICAL_REFERENCE_ROWS

    def share(factor):
        weighted = factor * projected
        return float(weighted / (anchor + weighted))

    return {
        "historical_reference_anchor_rows": anchor, "target_share": float(TARGET),
        "no_uplift_share": share(Fraction(1)) if projected is not None else None,
        "normalized_1_6x_share": share(ILLUSTRATIVE_FACTOR) if projected is not None else None,
        "minimum_factor_for_10pct": float(TARGET * anchor / ((1 - TARGET) * projected)) if projected else None,
    }


def cap_outcomes(samples, eligible, projects, cap):
    per_alias = {}
    for alias, row in sorted(samples.items()):
        initial = [row["bands"][band]["primary"] for band in BANDS]
        kept = initial if cap is None else [min(count, maximum) for count, maximum in zip(initial, cap, strict=True)]
        per_alias[alias] = {
            "eligible": alias in eligible, "project": row["project"], "patient": row["patient"],
            "primary_by_band": dict(zip(BANDS, kept, strict=True)), "primary_rows": sum(kept),
            "over_cap_primary_rows": sum(initial) - sum(kept), "normal_uninformative_rows": row["sensitivity"],
        }
    observed = {alias: row for alias, row in per_alias.items() if row["eligible"]}
    total, missing, estimates = project_rows(observed, projects)
    leave_one = {}
    for alias in observed:
        rows, absent, _ = project_rows({name: row for name, row in observed.items() if name != alias}, projects)
        leave_one[alias] = {"primary_rows": float(rows) if rows is not None else None, "missing_projects": absent}
    denom = sum(row["primary_rows"] for row in observed.values())
    patients = Counter()
    for row in observed.values():
        patients[row["patient"]] += row["primary_rows"]

    def shares(counts):
        return {name: (count / denom if denom else None) for name, count in sorted(counts.items())}

    return {
        "cap_by_band": dict(zip(BANDS, cap or (None, None), strict=True)), "per_alias": per_alias,
        "original_screen_primary_rows": sum(row["primary_rows"] for row in per_alias.values()),
        "split_safe_screen_primary_rows": denom, "by_project": estimates,
        "concentration": {
            "eligible_alias_share": shares({alias: row["primary_rows"] for alias, row in observed.items()}),
            "eligible_patient_share": shares(patients),
            "eligible_project_share": shares({name: row["observed_primary_rows"] for name, row in estimates.items()}),
        },
        "projection": {"primary_rows": float(total) if total is not None else None, "missing_projects": missing},
        "leave_one_out": leave_one, "relative_exposure": exposure(total),
    }


def run(args):
    bindings, data = {}, {}
    for name in INPUTS:
        option = name.replace("-", "_")
        data[name], bindings[name] = read_bound(
            getattr(args, option).resolve(), {"sha256": getattr(args, option + "_sha256")},
        )
    train, reserved = pool(data["train-pool"], "train_pool"), pool(data["reserved-pool"], "reserved")
    identity = people(data["patient-manifest"])
    eligible, projects, split = split_roster(train, reserved, identity)
    samples = screen_counts(data["screen"], train, identity)
    handoff = held_handoff(data["handoff"])
    observed = samples.keys() & eligible
    return {
        "schema": "wes_alt2_split_balance_projection.v1", "scope": "historical_screen_projection_only",
        "reference": "GRCh38", "split": split, "handoff": handoff,
        "observed": {
            "original_screen_aliases": sorted(samples), "eligible_aliases": sorted(observed),
            "excluded_screen_aliases": sorted(samples.keys() - eligible),
            "original_primary_rows": sum(row["primary"] for row in samples.values()),
            "original_sensitivity_rows": sum(row["sensitivity"] for row in samples.values()),
            "split_safe_primary_rows": sum(samples[alias]["primary"] for alias in observed),
            "split_safe_sensitivity_rows": sum(samples[alias]["sensitivity"] for alias in observed),
            "sensitivity_used_in_primary_projection": False,
        },
        "scenarios": {name: cap_outcomes(samples, eligible, projects, cap) for name, cap in CAPS.items()},
        "method": "Screened per-project alias means expanded to the split-safe alias roster. The multiplier "
                  "weights the candidate supplement against the historical full-cohort Reference anchor. "
                  "These are algebraic scenarios from screen counts on a limited subset.",
        "full_build_gate_g1": "hold",
        "remaining": ["P0.2 admitted-key planner and miner", "P0.3 independent label admission",
                      "P0.4 real consumer handoff"],
        "inputs": bindings,
        "implementation": {"sha256": read_bound(Path(__file__))[1]["sha256"], "python": platform.python_version()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in INPUTS:
        parser.add_argument(f"--{name}", type=Path, required=True)
        parser.add_argument(f"--{name}-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        if os.path.lexists(args.output):
            raise FileExistsError("output must be fresh")
        result = run(args)
        with tempfile.TemporaryDirectory(prefix=".wes-alt2-balance-", dir=args.output.parent) as tmp:
            stage = Path(tmp) / "balance.json"
            stage.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
            os.link(stage, args.output)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        parser.exit(2, f"WES ALT2 split balance failed: {error}\n")


if __name__ == "__main__":
    main()
