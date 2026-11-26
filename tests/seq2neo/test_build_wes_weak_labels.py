from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from build_wes_weak_labels import decide, native_refcall

BASE = dict(protected=False, provisional=False, workflow="NoConsensus", caller=None,
            native_counts=None, normal_ref=299, tumor_ref=299, germline=False)


@pytest.mark.parametrize(("override", "label"), [
    ({"protected": True, "provisional": True, "germline": True}, "Somatic"),
    ({"provisional": True}, None),
    ({"caller": "GERMLINE", "germline": True}, "Germline"),
    ({"caller": "GERMLINE"}, None),
    ({"germline": True}, None),
    ({"tumor_ref": None}, None),
    ({"normal_ref": 148}, None),
    ({"caller": "RefCall", "native_counts": "RefCall:40:3"}, None),
    ({}, "Reference"),
])
def test_weak_precedence_and_abstention(override, label):
    assert decide(**(BASE | override))[0] == label


def test_depth_tier_and_native_count_contradiction():
    assert decide(**(BASE | {"normal_ref": 149})) == ("Reference", "paired_clean_ref_149")
    assert decide(**BASE) == ("Reference", "paired_clean_ref_299")
    assert native_refcall("RefCall:40:2")
    assert not native_refcall("RefCall:39:2")
