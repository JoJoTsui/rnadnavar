from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_rna_opportunity import classify_rna_opportunity


@pytest.mark.parametrize(
    "present,vector,template_counts,expected",
    [
        (False, [0, 0, 0, 0], None, ("rna_unavailable", "rna_unavailable")),
        (True, [0, 0, 0, 0], (0, 0, 0, 0), ("zero_usable", "zero_usable")),
        (True, [20, 20, 0, 0], (10, 0, 0, 0), ("covered_zero_ALT", "covered_zero_ALT")),
        (True, [20, 18, 2, 0], (10, 2, 0, 2), ("covered_ALT", "reciprocal_mixed_only")),
        (True, [20, 18, 2, 0], (10, 2, 1, 1), ("covered_ALT", "ALT_only_template")),
        (True, [20, 18, 2, 0], (10, 2, 0, 1), ("covered_ALT", "ALT_other_template")),
        (True, [20, 18, 2, 0], (10, 0, 0, 0), ("covered_ALT", "covered_zero_ALT")),
    ],
)
def test_coverage_and_conflicting_template_states_are_distinct(present, vector, template_counts, expected):
    native = None if template_counts is None else dict(zip(
        ("templates", "alt_bearing", "alt_only", "reciprocal_mixed"), template_counts))
    assert classify_rna_opportunity(present, vector, native) == expected
