from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from build_wes_weak_labels import decide, native_refcall

BASE = dict(protected=False, provisional=False, workflow="NoConsensus", caller=None,
            native_counts=None, normal_ref=299, tumor_ref=299, germline=False)


@pytest.mark.parametrize(("override", "label"), [
    ({"protected": True, "provisional": True, "germline": True}, "Somatic"),
    ({"provisional": True}, None),
    ({"caller": "GERMLINE", "germline": True}, "Germline"),
    ({"caller": "GERMLINE"}, None),
    ({"germline": True}, None),
    ({"tumor_ref": None}, None),
    ({"normal_ref": 148}, None),
    ({"caller": "RefCall", "native_counts": "RefCall:40:3"}, None),
    ({}, "Reference"),
])
def test_weak_precedence_and_abstention(override, label):
    assert decide(**(BASE | override))[0] == label


def test_depth_tier_and_native_count_contradiction():
    assert decide(**(BASE | {"normal_ref": 149})) == ("Reference", "paired_clean_ref_149")
    assert decide(**BASE) == ("Reference", "paired_clean_ref_299")
    assert native_refcall("RefCall:40:2")
    assert not native_refcall("RefCall:39:2")


def test_candidate_ledger_preserves_unresolved_and_weak_targets(tmp_path):
    import polars as pl

    from build_wes_weak_labels import write_ledger

    records = [
        ("chr2", 10, "A", "G", "SNV", "NoConsensus", "GERMLINE", None, False,
         "weak_target", "Germline", "native_germline_with_balanced_normal"),
        ("chr2", 20, "C", "T", "SNV", "NoConsensus", None, None, True,
         "unresolved", None, "index_provisional"),
    ]
    entry = write_ledger(tmp_path, "sample", records)
    ledger = pl.read_parquet(tmp_path / entry["path"])
    assert entry["rows"] == 2
    assert ledger["sample_id"].to_list() == ["sample", "sample"]
    assert ledger["label_status"].to_list() == ["weak_target", "unresolved"]
    assert ledger["weak_target"].to_list() == ["Germline", None]
    with pytest.raises(ValueError, match="Duplicate allele"):
        write_ledger(tmp_path, "duplicate", records + records[:1])
