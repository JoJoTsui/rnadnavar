from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from compare_wes_cross_library_controls import arm_pairs, paired_counts


def test_every_tumor_half_has_same_and_cross_library_partners():
    arms = arm_pairs()
    assert len(set(arms)) == len(arms) == 8
    for library in ("LL", "IL"):
        for half in ("A", "B"):
            partners = {(nlib, nhalf) for tlib, thalf, nlib, nhalf in arms
                        if (tlib, thalf) == (library, half)}
            assert partners == {(nlib, nhalf) for nlib in ("LL", "IL")
                                for nhalf in ("A", "B") if nhalf != half}


def test_common_support_uses_same_exact_keys_under_both_role_assignments():
    all_keys = [("chr1", pos, "A", "C") for pos in (10, 20, 30, 40)]
    arms = {}
    for arm in arm_pairs():
        cross = arm[0] != arm[2]
        arms[arm] = {
            key: {
                "somatic": i in ((1, 3) if cross else (2, 3)),
                "support_match": i != (1 if cross else 2),
            }
            for i, key in enumerate(all_keys)
        }
    result = paired_counts(arms)
    assert result["LL_A"] == {
        "all_keys": {"neither": 1, "same_only": 1, "cross_only": 1, "both": 1},
        "common_support": {"neither": 1, "same_only": 0, "cross_only": 0, "both": 1},
    }


def test_missing_targets_or_arm_fail_closed():
    key = ("chr1", 10, "A", "C")
    arms = {arm: {key: {"somatic": False, "support_match": True}} for arm in arm_pairs()}
    first = arm_pairs()[0]
    arms[first] = {("chr1", 10, "A", "G"): {"somatic": False, "support_match": True}}
    with pytest.raises(ValueError, match="identical nonempty target keys"):
        paired_counts(arms)
    del arms[first]
    with pytest.raises(ValueError, match="exactly the eight"):
        paired_counts(arms)
