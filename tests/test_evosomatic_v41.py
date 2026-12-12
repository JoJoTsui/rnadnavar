"""Selection, integrity and leakage tests for the opt-in v4.1 data release."""

import copy

import pytest

from scripts.evosomatic_v41.selection import assign, checked_copy, read_checked


def inputs():
    train = {f"T{i:02}" for i in range(15)}
    valid = {"V00", "V01", "V02", "V03", "V04"}
    test = {"H00", "H01", "H02"}
    history = {s: "train" for s in train}
    history.update(dict.fromkeys(valid, "valid"))
    history.update(dict.fromkeys(test, "test"))
    history.update(alias="test", mixed="train", repeat="train")
    reps = train | valid | test | {"mixed"}
    return {
        "lists": {
            6: {"T00", "T04", "T05", "T06", "mixed"},
            12: {"T00", "T01", "T02", "T03", "V00", "V01", "H00", "H01", "mixed"},
            44: reps - {"T14", "V04"},
            51: reps,
            63: set(history) | {"legacy"},
        },
        "aliases": {"alias": "mixed", "repeat": "T00"},
        "history": history,
        "pools": dict(dict.fromkeys(history, "train_pool"), legacy="reserved"),
        "verdicts": dict(dict.fromkeys(history, "PASS"), T14="WARN", repeat="WARN"),
        "sealed": {"unseen"},
    }


def test_reproduce_nested_arms_and_explicit_exclusions():
    raw = inputs()
    result = assign(**raw, failed={"T13"})
    assert result["arms"]["4"] == ["T00", "T01", "T02", "T03"]
    assert result["arms"]["12"] == [f"T{i:02}" for i in range(12)]
    assert len(result["arms"]["all"]) == 13
    assert result["valid"] == [f"V{i:02}" for i in range(5)]
    assert result["test"] == ["H00", "H01"]
    assert result["excluded"] == {
        "H02": "outside_test_roster",
        "alias": "alias",
        "repeat": "alias",
        "legacy": "legacy",
        "T13": "identity",
        "T14": "qc",
        "mixed": "mixed",
    }
    alternate = copy.deepcopy(raw)
    alternate["history"] = dict(reversed(list(raw["history"].items())))
    assert result == assign(**alternate, failed={"T13"})


@pytest.mark.parametrize(
    "change", ["sealed", "crossed", "unknown", "pool", "core", "alias"]
)
def test_fail_closed_on_role_or_cohort_drift(change):
    raw = inputs()
    if change == "sealed":
        raw["sealed"].add("repeat")
    elif change == "crossed":
        raw["history"]["repeat"] = "test"
    elif change == "unknown":
        raw["history"].pop("T14")
    elif change == "pool":
        raw["pools"]["repeat"] = "reserved"
    elif change == "alias":
        raw["aliases"]["repeat"] = "unknown"
    with pytest.raises(ValueError):
        assign(**raw, failed={"T00"} if change == "core" else set())


def test_publication_rejects_wrong_hash_and_overwrite(tmp_path):
    source = tmp_path / "source"
    source.write_bytes(b"record\n")
    target = tmp_path / "output"
    from hashlib import sha256

    h = sha256(source.read_bytes()).hexdigest()
    checked_copy(source, target, h)
    assert read_checked(target, h) == source.read_bytes()
    with pytest.raises(FileExistsError):
        checked_copy(source, target, h)
    target.write_bytes(bytes(7))
    with pytest.raises(ValueError):
        read_checked(target, h)
    with pytest.raises(ValueError):
        checked_copy(target, tmp_path / "bad", h)
