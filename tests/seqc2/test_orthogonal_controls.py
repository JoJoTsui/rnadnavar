from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from audit_seqc2_orthogonal_controls import compare, merge_intervals


def test_repeat_capture_intervals_merge_before_containment():
    assert merge_intervals([(8, 10), (2, 9), (4, 5), (12, 15)]) == [(2, 10), (12, 15)]


def test_absent_or_shallow_other_assay_is_distinct_from_callable_ref():
    alt = {"depth": 40, "ref": 38, "alt": 2}
    ref = {"depth": 40, "ref": 40, "alt": 0}
    missing = {"depth": 0, "ref": 0, "alt": 0}
    counts = compare({"illumina": (ref, alt), "hifi": (ref, missing)})
    assert counts["all_roles_observable"] == 0
    assert counts["tumor:0.10:illumina_alt:hifi_unobserved"] == 1
    counts = compare({"illumina": (ref, alt), "hifi": (ref, ref)})
    assert counts["tumor:0.10:illumina_alt:hifi_ref_callable"] == 1
    assert counts["tumor:0.05:illumina_alt:hifi_ref_shallow"] == 1
    assert counts["tumor_alt_both"] == 0
