import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_germline_scout import nomination, summarize_templates


def test_mate_agreement_and_alt_orientation():
    reads = {i: [("A", 0, False)] for i in range(12)}
    reads.update({i: [("C", 0, False), ("C", 0, True)] for i in range(12, 20)})
    reads[20] = [("C", 0, False), ("A", 0, True)]
    reads[21] = [("T", 0, True)]
    assert summarize_templates(reads, "A", "C") == {
        "depth": 22, "ref": 12, "alt": 8, "ambiguous": 2, "alt_orientations": 2,
    }


@pytest.mark.parametrize(("normal", "tumor_alt", "af", "expected"), [
    ({"depth": 19, "ref": 11, "alt": 8}, 2, 0.01, "normal_shallow"),
    ({"depth": 20, "ref": 12, "alt": 8}, 2, 0.01, "supported_germline_nomination"),
    ({"depth": 30, "ref": 22, "alt": 8}, 2, 0.01, "normal_not_balanced"),
    ({"depth": 20, "ref": 9, "alt": 8, "ambiguous": 3}, 2, 0.01, "normal_not_balanced"),
    ({"depth": 20, "ref": 12, "alt": 8, "alt_orientations": 1}, 2, 0.01, "normal_not_balanced"),
    ({"depth": 20, "ref": 12, "alt": 8}, 2, None, "no_positive_population_af"),
    ({"depth": 20, "ref": 12, "alt": 8}, 2, 0, "no_positive_population_af"),
    ({"depth": 20, "ref": 12, "alt": 8}, 1, 0.01, "insufficient_clean_tumor_alt"),
])
def test_nomination_gates(normal, tumor_alt, af, expected):
    normal = {"ambiguous": 0, "alt_orientations": 2, **normal}
    assert nomination(normal, {"alt": tumor_alt}, af) == expected
