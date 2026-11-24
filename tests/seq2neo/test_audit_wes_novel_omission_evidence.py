from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_novel_omission_evidence import count_template_support, zero_alt_upper_bound


def test_mates_do_not_double_template_count_and_conflicts_stay_mixed():
    assert count_template_support({"same": ["REF", "REF"], "mixed": ["REF", "ALT"],
                                   "other": ["OTHER"], "alt": ["ALT"]}) == {
        "REF": 1, "ALT": 1, "OTHER": 1, "MIXED": 1,
    }


def test_ideal_zero_event_bound_crosses_five_percent_at_59():
    assert zero_alt_upper_bound(0) is None
    assert zero_alt_upper_bound(58) > 0.05 > zero_alt_upper_bound(59)
    assert zero_alt_upper_bound(10000) > 0
    with pytest.raises(ValueError):
        zero_alt_upper_bound(-1)
    with pytest.raises(ValueError):
        zero_alt_upper_bound(60, 1)
