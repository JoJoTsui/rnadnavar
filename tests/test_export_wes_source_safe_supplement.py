"""Verify source-aware novelty and weak-target admission."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pytest


sys.path.insert(0, str(Path(__file__).parents[1] / "bin"))
try:
    from export_wes_source_safe_supplement import bind_canonical, bind_groups, classify, frozen_matches, verify_features
finally:
    sys.path.pop(0)


def save(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))
    return sha256(path.read_bytes()).hexdigest()


def test_frozen_raw_sibling_hit_blocks_both_views(tmp_path):
    expected = ("chr1", 20, "A", "C")
    key = "chr1/shard"
    cache = tmp_path / "cohort_manifest.json"
    sources = []
    rows = []
    dtype = [("chrom", "S8"), ("pos", "i8"), ("ref", "S1"), ("alt", "S1"),
             ("raw_pos", "i8"), ("raw_ref", "S1"), ("raw_alt", "S1")]
    for alias, raw_alt in (("left", "G"), ("right", "C")):
        base = tmp_path / alias / "common_metadata"
        path = base / key / "sites.npy"
        path.parent.mkdir(parents=True)
        np.save(path, np.array([("chr1", 29, "T", "G", 19, "A", raw_alt)], dtype=dtype))
        manifest = save(base / "manifest.json", {"shards": [{
            "path": key, "chrom": "chr1", "sites": 1,
            "files": {"sites.npy": {"sha256": sha256(path.read_bytes()).hexdigest()}},
        }]})
        sources.append({"sample_id": alias, "path": str(base.parent), "fingerprint": alias,
                        "common_metadata_manifest_sha256": manifest})
        rows.append({"sample_id": alias, "relative_path": key, "source_fingerprint": alias,
                     "sites": 1, "common_metadata_path": f"common_metadata/{key}"})
    indices = {
        split: save(tmp_path / split / "index_manifest.json",
                    {"split": split, "shards": rows if split == "test" else []})
        for split in ("train", "valid", "test")
    }
    group = ("left", "right")
    matches = frozen_matches(cache, {"sources": sources, "indices": indices},
                             {group: {"chr1": {expected}}}, {})
    aliases = {alias: {"pilot_role": "candidate_training_pool"} for alias in group}
    candidate = [{"key": expected, "sample_id": alias, "row_id": alias, "weak_target": 0} for alias in group]
    ledger, selected = classify(candidate, aliases, dict.fromkeys(group, group), matches, {group: "left"})
    assert not selected
    assert {row["outcome"] for row in ledger} == {"frozen_overlap"}
    assert all(row["frozen_hits"] == [("right", "test")] for row in ledger)


def test_deterministic_selection_conflicts_and_partition():
    aliases = {alias: {"pilot_role": "candidate_training_pool", "donor_id": alias} for alias in ("left", "right")}
    groups = {"donor_and_source_linked_alias_groups": [["right", "left"]]}
    bound, by_alias = bind_groups({"aliases": [{"sample_id": a, **b} for a, b in aliases.items()]}, groups)
    rows = [{"sample_id": a, "row_id": a, "weak_target": 1, "key": ["chr1", 10, "A", "C"]}
            for a in ("right", "left")]
    canonical = {by_alias["left"]: "left"}
    ledger, selected = classify(rows, bound, by_alias, {}, canonical)
    assert selected == classify(rows[::-1], bound, by_alias, {}, canonical)[1]
    assert [r["row_id"] for r in selected] == ["left"]
    assert [r["outcome"] for r in ledger] == ["selected", "noncanonical_sample"]
    rows[0]["weak_target"] = 0
    ledger, selected = classify(rows, bound, by_alias, {}, canonical)
    assert not selected and all(r["conflicting_weak_targets"] for r in ledger)
    key = ("chr1", 10, "A", "C")
    ledger, selected = classify(rows, bound, by_alias, {(by_alias["left"], key): {("right", "train")}}, canonical)
    assert not selected and all(r["conflicting_weak_targets"] for r in ledger)
    aliases["right"]["pilot_role"] = "evaluation_only"
    with pytest.raises(ValueError, match="mixed pilot roles"):
        bind_groups({"aliases": [{"sample_id": a, **b} for a, b in aliases.items()]}, groups)


def test_feature_views_require_unique_bound_prefixes(tmp_path):
    path = tmp_path / "packet.npz"
    np.savez(path, **{"s0.precap": np.zeros((3, 4))})
    row = {"feature_file": str(path), "feature_array_prefix": "s0",
           "feature_sha256": sha256(path.read_bytes()).hexdigest()}
    verify_features([row], {})
    copy = path.with_name("copied.npz")
    copy.write_bytes(path.read_bytes())
    with pytest.raises(ValueError, match="shared feature identity"):
        verify_features([row, {**row, "feature_file": str(copy)}], {})
    with pytest.raises(ValueError, match="invalid feature receipt"):
        verify_features([{**row, "feature_array_prefix": "missing"}], {})


def test_canonical_roster_blocks_distinct_alleles_from_sibling_alias():
    group = ("left", "right")
    members = dict.fromkeys(group, group)
    aliases = {alias: {"pilot_role": "candidate_training_pool"} for alias in group}
    roster = {"reference": "GRCh38", "samples": [{"canonical_alias": "left", "source_group": group}]}
    canonical = bind_canonical(roster, aliases, members)
    rows = [{"row_id": alias, "sample_id": alias, "weak_target": 1, "key": ("chr1", pos, "A", "C")}
            for alias, pos in zip(group, (1, 2), strict=True)]
    ledger, selected = classify(rows, aliases, members, {}, canonical)
    assert [r["sample_id"] for r in selected] == ["left"]
    assert [r["outcome"] for r in ledger] == ["selected", "noncanonical_sample"]
    roster["samples"].append({"canonical_alias": "right", "source_group": group})
    with pytest.raises(ValueError, match="invalid canonical sample"):
        bind_canonical(roster, aliases, members)
