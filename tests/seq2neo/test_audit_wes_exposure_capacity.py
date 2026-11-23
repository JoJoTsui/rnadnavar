from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_exposure_capacity import exposure_capacity


def row(position, sample="s1", chrom="chr2", depth=25, normal=38, **overrides):
    return {
        "sample_id": sample, "patient_id": sample, "key": [chrom, position, "A", "G"],
        "tumor_depth": depth, "tumor_alt": 2, "normal_depth": normal, "normal_alt": 0,
        "normal_present": True, **overrides,
    }


def test_capacity_needs_two_distinct_references_in_the_same_cell():
    positives = [row(8), row(7), row(7, sample="s2"), row(9, depth=33)]
    references = [row(13), row(12), row(11), row(11, sample="s2"),
                  row(14, chrom="chr3"), row(15, normal=41), row(16, normal_present=False)]
    found = exposure_capacity(positives, references)
    assert [r["possible_blocks"] for r in found] == [1, 0, 0]
    assert [k[1] for k in found[0]["reference_keys"]] == [11, 12, 13]
    assert [k[1] for k in found[0]["positive_keys"]] == [7, 8]
    assert exposure_capacity(positives[::-1], references[::-1]) == found


def test_duplicate_sample_bound_allele_and_donor_conflicts_rejected():
    with pytest.raises(ValueError, match="duplicate exact sample allele"):
        exposure_capacity([row(7)], [row(7)])
    with pytest.raises(ValueError, match="conflicting patient"):
        exposure_capacity([row(7)], [row(12, patient_id="different")])
