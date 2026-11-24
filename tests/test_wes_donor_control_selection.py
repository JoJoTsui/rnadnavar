import importlib.util
from pathlib import Path

import pytest


path = Path(__file__).parents[1] / "bin" / "wes_donor_control_selection.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_quota_is_unchanged_under_input_permutation():
    rows = [{"sample_id": alias, "key": ("chr4", pos, "A", "C"), "tumor_cell": cell}
            for alias in ("a", "b") for pos in range(10) for cell in [("20-39",) if pos < 5 else ("40+",)]]
    chosen = module.choose_controls(rows, 69083, 3)
    assert chosen == module.choose_controls(reversed(rows), 69083, 3)
    assert [r["tumor_cell"] for r in chosen] == [("20-39",)] * 3 + [("40+",)] * 3
    assert all(r in rows for r in chosen)


def test_duplicate_allele_is_rejected_and_zero_quota_yields_no_rows():
    r = {"sample_id": "a", "key": ("chr4", 1, "A", "C"), "tumor_cell": ("40+",)}
    with pytest.raises(ValueError):
        module.choose_controls([r, r], 1, 3)
    assert module.choose_controls([r], 1, 0) == []
