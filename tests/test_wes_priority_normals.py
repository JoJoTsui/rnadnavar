import importlib.util
from pathlib import Path

import pytest


script = Path(__file__).parents[1] / "bin" / "select_wes_priority_normals.py"
spec = importlib.util.spec_from_file_location(script.stem, script)
panel = importlib.util.module_from_spec(spec)
spec.loader.exec_module(panel)


def normal(alias, donor, older):
    return {"sample_id": alias, "donor_id": donor, "older_index": older}


def test_exact_donor_exclusion_and_deterministic_current_alias():
    candidates = [
        normal("stale", "b", True), normal("b2", "b", False),
        normal("b1", "b", False), normal("a1", "a", False),
        normal("target", "target", False), normal("unknown", "other", None),
    ]
    expected = [candidates[3], candidates[2]]
    assert panel.select_current_normals(candidates, {"target"}) == expected
    assert panel.select_current_normals(list(reversed(candidates)), {"target"}) == expected


def test_duplicate_alias_fails_closed():
    with pytest.raises(ValueError, match="duplicate"):
        panel.select_current_normals([normal("a", "a", False), normal("a", "b", True)], set())
