#!/usr/bin/env python3
"""Inventory public archive leads for independent WES confirmation by DNA role."""

import argparse
from collections import Counter, defaultdict
import csv
import json
import re
from pathlib import Path

from audit_wes_reference_opportunity import checked, digest, read


def lead(original, candidate, role):
    if candidate["Run"] == original["Run"] or candidate["LibrarySource"] != "GENOMIC":
        return None
    original_hash, current_hash = (row["ReadHash"].strip().lower() for row in (original, candidate))
    hashes_valid = all(re.fullmatch(r"[0-9a-f]{32}", digest) for digest in (original_hash, current_hash))
    if hashes_valid and original_hash == current_hash:
        for field in ("spots", "bases"):
            expected, observed = original[field], candidate[field]
            if not expected.isdecimal() or not observed.isdecimal() or int(expected) <= 0 or int(expected) != int(observed):
                return "read_hash_count_conflict"
        return "read_duplicate"
    specimen = original["BioSample"]
    subject = original["Subject_ID"]
    same_specimen = bool(specimen and candidate["BioSample"] == specimen)
    same_subject = bool(subject and candidate["Subject_ID"] == subject
                        and candidate["BioProject"] == original["BioProject"])
    if not (same_specimen or same_subject):
        return None
    if not specimen or not candidate["BioSample"]:
        return "same_submitted_subject_unresolved_biosample"
    role_state = {"yes": "tumor", "no": "normal"}.get(candidate["Tumor"].lower())
    relation = "same_biosample" if same_specimen else "same_submitted_subject_different_biosample"
    if role_state is None:
        return f"{relation}_unknown_role"
    if role_state != role:
        return f"{relation}_other_role"
    if not hashes_valid:
        return f"{relation}_unknown_read_independence"
    if same_specimen:
        distinct = all(original[k] and candidate[k] and original[k] != candidate[k]
                       for k in ("Experiment", "LibraryName"))
        return ("same_biosample_distinct_archive_library" if distinct
                else "same_biosample_unresolved_library")
    return "same_submitted_subject_different_biosample_matching_role"


def run(completion, stage, roster_path, roster_sha, packet, manifest_sha, runinfo):
    completion_data = read(completion)
    stage_data = read(checked(stage, completion_data["candidate_cohort_sha256"]))
    roster = read(checked(roster_path, roster_sha))
    manifest = read(checked(packet / "operator-only/manifest.json", manifest_sha))
    if (completion_data["status"] != "COMPLETE"
            or manifest["source_sha256"][str(stage)] != digest(stage)):
        raise ValueError("Panel does not bind the completed frozen stage")
    key_path = checked(packet / "operator-only/private-key.json",
                       manifest["packet_sha256"]["operator-only/private-key.json"])
    key = read(key_path)
    samples = set(stage_data["receipts"])
    panel = {row["sample"] for row in key}
    if not panel <= samples or len(key) != manifest["selected"]:
        raise ValueError("Panel roster or candidate count mismatch")
    expected = {path for path in roster["source_sha256"] if path.endswith("-runinfo.csv")}
    if len(expected) != 2 or len(runinfo) != 2 or {str(path) for path in runinfo} != expected:
        raise ValueError("Require both frozen public run-info snapshots")
    public = {}
    for path in runinfo:
        with checked(path, roster["source_sha256"][str(path)]).open(newline="") as file:
            for row in csv.DictReader(file):
                if public.setdefault(row["Run"], row) != row:
                    raise ValueError("Conflicting public accession records")
    sources = defaultdict(dict)
    for run_id, owners in roster["run_owners"].items():
        for sample, role, *_ in owners:
            if sample in samples:
                if role in sources[sample] or role not in {"normal", "tumor"}:
                    raise ValueError("Ambiguous staged DNA role")
                sources[sample][role] = public[run_id]
    if set(sources) != samples or any(set(roles) != {"normal", "tumor"} for roles in sources.values()):
        raise ValueError("Incomplete public DNA source roster")

    by_sample = {}
    for sample, roles in sorted(sources.items()):
        by_sample[sample] = {}
        for role, original in roles.items():
            groups = defaultdict(list)
            for candidate in public.values():
                state = lead(original, candidate, role)
                if state:
                    groups[state].append(candidate["Run"])
            by_sample[sample][role] = {
                "original": original["Run"],
                "missing_submitted_subject": not original["Subject_ID"],
                "archive_role_agrees": original["Tumor"] == {"normal": "no", "tumor": "yes"}[role],
                "leads": groups,
            }
    counts = {}
    for scope, subset in (("stage", samples), ("panel", panel)):
        for role in ("normal", "tumor"):
            counts[f"{scope}:{role}"] = Counter(
                state for sample in subset for state in by_sample[sample][role]["leads"]
            )
    protected = Counter(row["sample"] for row in key if row["nomination_pool"] == "protected_somatic")
    tumor_lead = "same_submitted_subject_different_biosample_matching_role"
    return {
        "status": "PUBLIC_METADATA_LEADS_ONLY",
        "stage_samples": len(samples), "panel_samples": len(panel),
        "archive_runs": len(public), "groups_with_lead_by_role": counts,
        "protected_somatic_with_different_biosample_tumor_lead": sum(
            count for sample, count in protected.items()
            if tumor_lead in by_sample[sample]["tumor"]["leads"]
        ),
        "by_sample": by_sample, "supervised_labels_attached": 0,
        "source_sha256": {str(p): digest(p) for p in (
            Path(__file__), completion, stage, roster_path, key_path,
            packet / "operator-only/manifest.json", *runinfo,
        )},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("completion", "stage", "roster", "packet"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--roster-sha256", required=True)
    parser.add_argument("--manifest-sha256", required=True)
    parser.add_argument("--runinfo", type=Path, nargs="+", required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.completion, args.stage, args.roster, args.roster_sha256,
                         args.packet, args.manifest_sha256, args.runinfo),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
