from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_paired_alt_draw import paired_template_groups


def test_pair_replaces_alt_groups_at_fixed_depth_with_common_ref_reserve():
    alt = {("rg", f"alt{i}") for i in range(5)}
    ref = {("rg", f"ref{i}") for i in range(50)}
    pair = paired_template_groups(alt, ref, 4, "anchor", "seed")
    depth, attenuated = pair["depth_only"], pair["depth_and_alt"]
    assert len(depth) == len(attenuated) == 31
    assert len(depth & alt) == 5 and len(attenuated & alt) == 2
    assert depth - attenuated <= alt and attenuated - depth <= ref
    assert len(depth - attenuated) == len(attenuated - depth) == 3
    assert pair == paired_template_groups(sorted(alt), sorted(ref), 4, "anchor", "seed")


def test_pair_reports_unreachable_geometry_and_rejects_bad_inputs():
    alt = {"a", "b", "c"}
    assert paired_template_groups(alt, {"r"}, 0, "anchor", "seed") is None
    assert paired_template_groups(alt, {"r"}, 35, "anchor", "seed") is None
    with pytest.raises(ValueError, match="disjoint"):
        paired_template_groups(alt, {"c"}, 0, "anchor", "seed")
    with pytest.raises(ValueError, match="fixed_depth"):
        paired_template_groups(alt, {"r"}, -1, "anchor", "seed")
