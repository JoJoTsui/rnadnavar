import importlib.util
from pathlib import Path
import sys

import pytest


bin_dir = Path(__file__).parents[1] / "bin"
spec = importlib.util.spec_from_file_location("alt2_expansion", bin_dir / "freeze_wes_alt2_expansion.py")
freeze = importlib.util.module_from_spec(spec)
sys.path.insert(0, str(bin_dir))
try:
    spec.loader.exec_module(freeze)
finally:
    sys.path.pop(0)


def row(pos, strict=True):
    return {
        "sample_id": "sample", "key": ["chr1", pos, "A", "C"],
        "training_target": None, "model_ALT2_profile": strict,
    }


def test_score_blind_selection_and_existing_packet_exclusions():
    source = [row(1), row(2), row(3), row(4, False), row(5)]
    census = [{**r, "prediction": "Somatic" if i % 2 else "Reference"} for i, r in enumerate(source)]
    selected = freeze.select(source, census, [row(1)], [row(2)])
    assert selected["strict_profiles"] == 4
    assert selected["strict_previously_tested"] == 1
    assert selected["strict_weak_packet_excluded"] == 1
    assert [r["key"][1] for r in selected["rows"]] == [3, 5]


def test_duplicate_and_malformed_alleles_are_rejected():
    with pytest.raises(ValueError, match="duplicate"):
        freeze.exact_index([row(1), row(1)])
    with pytest.raises(ValueError, match="invalid"):
        freeze.exact_index([row(0)])


def test_census_must_match_archived_frame():
    with pytest.raises(ValueError, match="identities"):
        freeze.select([row(1)], [row(2)], [], [])
