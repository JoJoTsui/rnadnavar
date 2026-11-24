import importlib.util
from pathlib import Path

import pytest


script = Path(__file__).parents[1] / "bin" / "audit_wes_germline_disagreements.py"
spec = importlib.util.spec_from_file_location(script.stem, script)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


@pytest.mark.parametrize(("counts", "expected"), [
    ([0, 0, 0, 0], "no_coverage"),
    ([19, 16, 3, 0], "shallow_lt20"),
    ([20, 20, 0, 0], "covered_zero_alt"),
    ([20, 18, 2, 0], "covered_alt_lt3"),
    ([20, 17, 3, 0], "covered_alt_ge3_low_fraction"),
    ([20, 16, 4, 0], "covered_alt_ge3_higher_fraction"),
])
def test_archived_normal_support_boundary(counts, expected):
    assert audit.normal_support_bin(counts) == expected


@pytest.mark.parametrize("counts", [[2, 2, 1, 0], [5, 2, -1, 3], [20, 0, False, 0], [20, 0, 0]])
def test_invalid_input_fails_closed(counts):
    with pytest.raises(ValueError):
        audit.normal_support_bin(counts)
