"""Check the score-independent WES scout ranking and source boundaries."""
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).parents[1] / "bin"))
try:
    from select_wes_stratified_disagreements import sample_rows, source_stratum
finally:
    sys.path.pop(0)


def test_buffered_sampling_matches_full_sort_and_counts_unselected_rows():
    rows = [(stratum, ("chr2", i, "A", "C")) for stratum in ("low", "above", "zero")
            for i in range(100, 0, -1)]
    quotas = {"low": 15, "above": 3, "zero": 0}
    expected = {}
    for stratum, quota in quotas.items():
        keys = [key for name, key in rows if name == stratum]

        def rank(key):
            return sha256(json.dumps(["fixed", stratum, key], separators=(",", ":")).encode()).digest(), key

        expected[stratum] = (len(keys), sorted(keys, key=rank)[:quota])
    assert sample_rows(iter(rows), quotas, "fixed") == expected
    assert sample_rows(reversed(rows), quotas, "fixed") == expected


def test_caller_membership_and_depth_define_scout_strata():
    row = {"chrom": "chr2", "kind": "SNV", "workflow": "NoConsensus",
           "caller": "RefCall", "caller_filter_dp_ad": "RefCall:20:2"}
    assert source_stratum(row) == "refcall_ALT2"
    assert source_stratum(row | {"caller_filter_dp_ad": "RefCall:19:2"}) is None
    assert source_stratum(row | {"caller_filter_dp_ad": "RefCall:39:3"}) == "refcall_ALT_above_two"
    assert source_stratum(row | {"workflow": "NoConsensus+Somatic"}) is None
    assert source_stratum(row | {"chrom": "chr1"}) is None
    assert source_stratum(row | {"caller": "", "caller_filter_dp_ad": ""}) == "noconsensus_without_caller"
