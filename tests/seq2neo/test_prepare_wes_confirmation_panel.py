from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from prepare_wes_confirmation_panel import draw


def test_panel_preserves_protected_controls_and_blinds_reviewer():
    somatic = [("chr1", i, "A", "G") for i in range(1, 4)]
    reference = [("chr1", i, "A", "T") for i in range(1, 4)]
    cells = {
        ("s1", "SNV", "protected_somatic"): somatic,
        ("s1", "SNV", "paired_ref_opportunity_1pct"): reference,
        ("s1", "insertion", "germline_proposal"): [],
    }
    blinded, key, totals = draw(cells, b"secret", cap=1)
    assert len(blinded) == len(key) == 4
    assert all(set(row) == {"case_id", "sample_code", "allele"} for row in blinded)
    assert {row["case_id"] for row in blinded} == {row["case_id"] for row in key}
    assert totals["s1|SNV|protected_somatic"] == {"eligible": 3, "selected": 3}
    assert totals["s1|SNV|paired_ref_opportunity_1pct"] == {"eligible": 3, "selected": 1}
    assert totals["s1|insertion|germline_proposal"] == {"eligible": 0, "selected": 0}
    assert draw({cell: alleles[::-1] for cell, alleles in cells.items()}, b"secret", cap=1)[0] == blinded


def test_duplicate_pool_membership_fails():
    keys = [("chr1", 1, "A", "G")]
    with pytest.raises(ValueError, match="Duplicate"):
        draw({("s1", "SNV", "protected_somatic"): keys,
              ("s1", "SNV", "germline_proposal"): keys}, b"secret")
