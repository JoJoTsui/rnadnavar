"""Reconcile the frozen Seq2Neo workflow and donor roles without opening sample files."""

import csv
import json
from collections import Counter
from pathlib import Path

from scripts.evosomatic_inputs import V5_SHA, sha256

WORKFLOW = "manifests/workflow63.tsv"
SELECTION = "training/seq2neo_v4.1/selection.json"
DATASET = "training/seq2neo_v4.1/dataset.json"
POLICY = "model-inputs-v3/development/seq2neo_v5_label_policy.json"
MANIFESTS = {
    role: f"model-inputs-v3/development/seq2neo_v5_{role}.json"
    for role in ("train", "valid")
}
SOURCE_SHA = {
    WORKFLOW: "eaf907d1ba70c11242785f8896ff55ed5dca33618ddf76b5c92121ab1fd5ae63",
    SELECTION: "9ae46358b9db5bd6ae196b39772ddf50d2485dcfc925c0a466f275c528614f04",
    DATASET: "a05c1c6969182a2a3dafe6a692f58de64025af8cca146fb74ebae2eae27b0659",
    POLICY: "082a1b433cdfa562d85f768c3f374c77523e1799a046e91a9dc7dd9ec2e0ac2a",
    **{path: V5_SHA[role] for role, path in MANIFESTS.items()},
}


def cohort(datasets: Path) -> dict:
    """Return a metadata-only ledger indexed by one-based workflow data row."""
    sources = {path: sha256(datasets / path, pin) for path, pin in SOURCE_SHA.items()}
    with (datasets / WORKFLOW).open(newline="") as stream:
        workflow = list(csv.DictReader(stream, delimiter="\t"))
    selection = json.loads((datasets / SELECTION).read_text())
    dataset = json.loads((datasets / DATASET).read_text())
    policy = json.loads((datasets / POLICY).read_text())
    splits = policy["split_policy"]
    names = [row["sample_id"] for row in workflow]
    arms = selection["arms"]
    groups = {
        "train": arms["all"],
        "valid": selection["valid"],
        "test": selection["test"],
    }
    excluded = selection["excluded"]
    roles = {name: role for role, group in groups.items() for name in group}
    counts = {role: len(group) for role, group in groups.items()}
    counts.update(excluded=len(excluded), total=len(names))
    if (
        counts != {"train": 29, "valid": 7, "test": 2, "excluded": 25, "total": 63}
        or len(set(names)) != 63
        or set(roles) | set(excluded) != set(names)
        or arms["4"] != arms["all"][:4]
        or arms["12"] != arms["all"][:12]
    ):
        raise ValueError("Invalid workflow partition or selection arms")

    reasons = Counter(excluded.values())
    aliases = selection["aliases"]
    if (
        reasons != selection["exclusion_counts"]
        or reasons
        != {
            "alias": 7,
            "identity": 1,
            "legacy": 5,
            "mixed": 5,
            "outside_test_roster": 5,
            "qc": 2,
        }
        or set(aliases)
        != {name for name, reason in excluded.items() if reason == "alias"}
        or not set(aliases.values()) <= set(names) - set(aliases)
    ):
        raise ValueError("Inconsistent alias map or exclusion counts")

    # The release also has two external benchmarks outside workflow63.
    records = dataset["records"]
    if (
        dataset["selection_sha256"] != sources[SELECTION]
        or {k: v["role"] for k, v in records.items() if v["role"] != "benchmark"}
        != roles
        or len(records) != len(roles) + 2
        or set(records).intersection(excluded)
    ):
        raise ValueError("Original dataset roles or selection digest disagree")

    # Sealed groups are an independent reservation, not another count of test rows.
    sealed = splits["sealed_confirmation_groups"]
    if not sealed == dataset["reserved_groups"] == selection["sealed_count"] == 13:
        raise ValueError("Inconsistent sealed confirmation groups")
    status = "review_ready_not_training_approved"
    if (
        not selection["calibration"]
        == dataset["calibration"]
        == splits["calibration"]
        == "HOLD"
        or selection["development_only"] is not True
        or dataset["training_roles"] != ["train"]
        or splits["seq2neo_historical_test"]["training_allowed"] is not False
        or any(row["handoff_status"] != status for row in workflow)
    ):
        raise ValueError("Training, handoff or calibration policy changed")

    chroms = {
        role: [f"chr{n}" for n in numbers]
        for role, numbers in selection["chromosomes"].items()
    }
    for role, key in (
        ("valid", "seq2neo_v5_fixed_report_set"),
        ("test", "seq2neo_historical_test"),
    ):
        report = splits[key]
        if (
            report["split"] != role
            or report["donors"] != counts[role]
            or report["chromosomes"] != chroms[role]
        ):
            raise ValueError(f"Inconsistent {role} reservation")

    folds = {}
    for role, path in MANIFESTS.items():
        manifest = json.loads((datasets / path).read_text())
        samples = manifest["samples"]
        if (
            manifest["split"] != role
            or manifest["assembly"] != dataset["assembly"]
            or manifest["dataset_version"] != policy["dataset_version"]
            or manifest["label_policy"] != policy["supervised_label_source"]
            or manifest["chromosomes"] != chroms[role]
            or policy["counts"][role]["donors"] != counts[role]
            or [sample["sample_id"] for sample in samples] != groups[role]
            or any(sample["split"] != role for sample in samples)
        ):
            raise ValueError(f"Inconsistent v5 {role} roster")
        for index, sample in enumerate(samples):
            fold = sample["selection_fold"]
            if fold != (index % 5 if role == "train" else None):
                raise ValueError(f"Inconsistent {role} selection fold")
            folds[sample["sample_id"]] = fold

    return {
        "counts": counts,
        "exclusion_counts": dict(reasons),
        "sealed_groups": sealed,
        "sources": sources,
        "policy": {
            "assembly": dataset["assembly"],
            "dataset_version": policy["dataset_version"],
            "supervised_label_source": policy["supervised_label_source"],
            "handoff_status": status,
            "development_only": selection["development_only"],
            "training_roles": dataset["training_roles"],
            "chromosomes": chroms,
            "validation": "report_only",
            "test_training_allowed": False,
            "calibration": splits["calibration"],
        },
        "rows": [
            {
                "workflow_row": index,
                "role": roles.get(name, "excluded"),
                "reason": excluded.get(name),
                "selection_fold": folds.get(name),
            }
            for index, name in enumerate(names, start=1)
        ],
    }
