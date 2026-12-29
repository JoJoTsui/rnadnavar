"""Synthetic cohort metadata only. No released donor or sample data is needed."""

import json
from collections import Counter

import pytest

from scripts import evosomatic_formal_roster as roster
from scripts.evosomatic_inputs import sha256


@pytest.fixture
def release(tmp_path, monkeypatch):
    names = [f"synthetic-{i}" for i in range(63)]
    train, valid, test = names[:29], names[29:36], names[36:38]
    reasons = ["alias"] * 7 + ["identity"] + ["legacy"] * 5 + ["mixed"] * 5
    reasons += ["outside_test_roster"] * 5 + ["qc"] * 2
    excluded = dict(zip(names[38:], reasons, strict=True))
    chromosomes = {"train": list(range(2, 21)), "valid": [21, 22], "test": [1]}
    selection = {
        "arms": {"4": train[:4], "12": train[:12], "all": train},
        "valid": valid,
        "test": test,
        "aliases": dict(zip(names[38:45], train[:2] + names[45:50], strict=True)),
        "excluded": excluded,
        "exclusion_counts": Counter(reasons),
        "sealed_count": 13,
        "calibration": "HOLD",
        "development_only": True,
        "chromosomes": chromosomes,
    }
    workflow = tmp_path / roster.WORKFLOW
    workflow.parent.mkdir(parents=True)
    workflow.write_text(
        "sample_id\thandoff_status\n"
        + "".join(f"{name}\treview_ready_not_training_approved\n" for name in names)
    )
    pins = {roster.WORKFLOW: sha256(workflow)}
    monkeypatch.setattr(roster, "SOURCE_SHA", pins)

    def write(path, data):
        file = tmp_path / path
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(json.dumps(data))
        pins[path] = sha256(file)

    write(roster.SELECTION, selection)
    roles = {"train": train, "valid": valid, "test": test, "benchmark": ["a", "b"]}
    write(
        roster.DATASET,
        {
            "selection_sha256": pins[roster.SELECTION],
            "records": {
                name: {"role": role} for role, ids in roles.items() for name in ids
            },
            "reserved_groups": 13,
            "training_roles": ["train"],
            "calibration": "HOLD",
            "assembly": "GRCh38",
        },
    )
    splits = {
        "calibration": "HOLD",
        "sealed_confirmation_groups": 13,
        "seq2neo_v5_fixed_report_set": {
            "split": "valid",
            "donors": 7,
            "chromosomes": ["chr21", "chr22"],
        },
        "seq2neo_historical_test": {
            "split": "test",
            "donors": 2,
            "chromosomes": ["chr1"],
            "training_allowed": False,
        },
    }
    write(
        roster.POLICY,
        {
            "dataset_version": "seq2neo_v5_primary_v1",
            "supervised_label_source": "primary_reviewed_only",
            "split_policy": splits,
            "counts": {"train": {"donors": 29}, "valid": {"donors": 7}},
        },
    )
    for role in ("train", "valid"):
        write(
            roster.MANIFESTS[role],
            {
                "split": role,
                "dataset_version": "seq2neo_v5_primary_v1",
                "label_policy": "primary_reviewed_only",
                "assembly": "GRCh38",
                "chromosomes": [f"chr{n}" for n in chromosomes[role]],
                "samples": [
                    {
                        "sample_id": name,
                        "selection_fold": i % 5 if role == "train" else None,
                        "split": role,
                    }
                    for i, name in enumerate(roles[role])
                ],
            },
        )
    return tmp_path, write


def test_complete_cohort_ledger_keeps_original_roles_and_withholds_ids(release):
    root, _ = release
    ledger = roster.cohort(root)
    assert ledger["counts"] == {
        "train": 29,
        "valid": 7,
        "test": 2,
        "excluded": 25,
        "total": 63,
    }
    assert ledger["exclusion_counts"]["alias"] == 7
    assert ledger["sealed_groups"] == 13
    assert ledger["sources"] == roster.SOURCE_SHA
    assert ledger["policy"]["calibration"] == "HOLD"
    assert [row["workflow_row"] for row in ledger["rows"]] == list(range(1, 64))
    assert ledger["rows"][29]["role"] == "valid"
    assert ledger["rows"][36]["role"] == "test"
    assert ledger["rows"][38]["reason"] == "alias"
    assert "synthetic-" not in json.dumps(ledger)


def test_unpinned_source_rejected(release):
    root, _ = release
    (root / roster.POLICY).write_text("{}")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        roster.cohort(root)


@pytest.mark.parametrize(
    ("source", "change", "error"),
    [
        (
            roster.SELECTION,
            lambda j: j["valid"].__setitem__(0, "synthetic-0"),
            "partition",
        ),
        (roster.SELECTION, lambda j: j["aliases"].clear(), "alias"),
        (
            roster.DATASET,
            lambda j: j["records"]["synthetic-0"].update(role="test"),
            "roles",
        ),
        (
            roster.POLICY,
            lambda j: j["split_policy"].update(sealed_confirmation_groups=12),
            "sealed",
        ),
        (
            roster.POLICY,
            lambda j: j["split_policy"].update(calibration="OPEN"),
            "calibration",
        ),
        (roster.MANIFESTS["train"], lambda j: j["samples"].reverse(), "roster"),
        (
            roster.MANIFESTS["train"],
            lambda j: j["samples"][0].update(selection_fold=3),
            "fold",
        ),
        (
            roster.MANIFESTS["valid"],
            lambda j: j["samples"][0].update(selection_fold=0),
            "fold",
        ),
    ],
)
def test_inconsistent_metadata_rejected_even_when_repinned(
    release, source, change, error
):
    root, write = release
    value = json.loads((root / source).read_text())
    change(value)
    write(source, value)
    if source == roster.SELECTION:
        data = json.loads((root / roster.DATASET).read_text())
        data["selection_sha256"] = roster.SOURCE_SHA[source]
        write(roster.DATASET, data)
    with pytest.raises(ValueError, match=error):
        roster.cohort(root)
