import importlib.util
from pathlib import Path
import sys

import pytest


bin_dir = Path(__file__).parents[1] / "bin"
spec = importlib.util.spec_from_file_location("merge_supplement", bin_dir / "merge_wes_exploratory_supplement.py")
merge = importlib.util.module_from_spec(spec)
sys.path.insert(0, str(bin_dir))
try:
    spec.loader.exec_module(merge)
finally:
    sys.path.pop(0)


def row(position, count=20, **updates):
    return {
        "sample_id": "s", "key": ["chr1", position, "A", "C"],
        "native_pre_cap": [[count, count - 2, 2, 0]], "frozen_prediction": "Somatic",
        "training_target": None, "biological_target": None,
        "feature_sha256": "test", "occurrence_id": str(position), **updates,
    }


def test_merge_uses_exact_key_with_different_counts_in_same_sample():
    first = [row(1), row(2, count=28)]
    replace = row(2, count=28, feature_sha256="latest")
    second = [replace, row(3)]
    out, overlap = merge.merge_feature_rows(first, second)
    assert overlap == 1 and out == [first[0], replace, second[1]]


@pytest.mark.parametrize("second", [[row(1, 25)], [row(1, frozen_prediction="Reference")]])
def test_inconsistent_duplicate_is_rejected(second):
    with pytest.raises(ValueError, match="differs"):
        merge.merge_feature_rows([row(1)], second)


def test_targets_and_within_manifest_duplicates_are_rejected():
    with pytest.raises(ValueError, match="duplicate"):
        merge.merge_feature_rows([row(1), row(1)], [])
    with pytest.raises(ValueError, match="targets"):
        merge.merge_feature_rows([row(1, weak_target=0)], [])
    with pytest.raises(ValueError, match="targets"):
        merge.merge_feature_rows([row(1, training_target=0)], [])


def test_attach_priority_preserves_original_target_and_checks_feature_binding():
    original = row(1)
    replay = {"features_equal": True, "class_target": None, "sample_id": "s", "key": original["key"],
              "old_class": "Somatic", "new_class": "Somatic"}
    evidence = {**original, "index_recheck": replay,
                "other_donor_normal_recurrence": {"key": original["key"], "donors_with_focal_ALT": 2}}
    result, = merge.attach_priority_evidence([original], [evidence])
    assert result["other_donor_normal_recurrence"] == evidence["other_donor_normal_recurrence"]
    assert "index_recheck" not in original and result["training_target"] is None
    with pytest.raises(ValueError, match="binding"):
        merge.attach_priority_evidence([original], [{**evidence, "feature_sha256": "other"}])

    with pytest.raises(ValueError, match="identities"):
        merge.attach_priority_evidence([original], [{**evidence, "index_recheck": {**replay, "key": row(2)["key"]}}])
