from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_approved_hard_fragments import concordant_alt_pair_count, hard_label_example


def test_only_exact_opposite_alt_mates_count_once():
    def observation(base, mate):
        return base, mate, False, False, False

    a1, a2 = observation("A", 64), observation("A", 128)
    c2 = observation("C", 128)
    assert concordant_alt_pair_count({
        ("library", "one"): [a2, a1],
        ("library", "singleton"): [a1],
        ("library", "discordant"): [a1, c2],
        ("library", "ambiguous"): [a1, a2, c2],
        ("library", "repeated-mate"): [a1, a1],
    }, "A") == 1


@pytest.mark.parametrize(("class_code", "margin", "expected"), [
    (0, -2.0, True),
    (0, -2.01, False),
    (0, 5.0, True),
    (2, -2.0, True),
    (2, 2.0, True),
    (2, 2.01, False),
    (2, -5.0, False),
])
def test_margin_cutoffs_are_inclusive(class_code, margin, expected):
    assert hard_label_example(class_code, margin) is expected


def test_unknown_label_and_unscored_cases_are_not_eligible():
    with pytest.raises(ValueError, match="class code"):
        hard_label_example(1, 0.0)
    with pytest.raises(ValueError, match="finite"):
        hard_label_example(0, None)
    with pytest.raises(ValueError, match="finite"):
        hard_label_example(2, float("nan"))
