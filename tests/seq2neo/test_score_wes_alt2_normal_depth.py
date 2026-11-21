"""Check which native arrays may vary in the matched-normal intervention."""

from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples" / "seq2neo" / "scripts"))
from score_wes_alt2_normal_depth import check_normal_only


def sample():
    return {
        "precap": np.zeros((3, 4), dtype="uint32"),
        "reference_valid": np.ones((51,), dtype="uint8"),
        "variant_type": 0,
        "length_delta": 0,
        "modalities": {
            role: {"read_base": np.ones((1, 51), dtype="uint8")}
            for role in ("tumor_dna", "normal_dna", "tumor_rna")
        },
    }


def test_counterfactual_accepts_normal_changes_only():
    old, new = sample(), sample()
    new["precap"][1, 0] = 12
    new["modalities"]["normal_dna"]["read_base"][0, 0] = 2
    check_normal_only(old, new, False, ("precap", "reference_valid"))
    with pytest.raises(ValueError, match="fixed array"):
        check_normal_only(old, new, True, ("precap", "reference_valid"))
    new["modalities"]["tumor_dna"]["read_base"][0, 0] = 2
    with pytest.raises(ValueError, match="fixed read array"):
        check_normal_only(old, new, False, ("precap", "reference_valid"))
