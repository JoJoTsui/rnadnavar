import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from audit_seqc2_wes_class_controls import tally, vaf_band


def counts(ref, alt, unresolved=0):
    return {"ref": ref, "alt": alt, "depth": ref + alt + unresolved}


def test_valid_and_unknown_vaf_strata():
    assert vaf_band(0.0) == "lt_0.05"
    assert vaf_band(0.05) == "lt_0.10"
    assert vaf_band(1.0) == "ge_0.20"
    assert {vaf_band(value) for value in (None, math.nan, -0.1, 1.1)} == {"unknown"}


def test_zero_coverage_and_ambiguous_evidence_do_not_pass_reference():
    result = tally(counts(0, 0), counts(299, 0, 1))
    assert result["normal_state_unobservable"] == 1
    assert result["tumor_state_nonfocal_or_ambiguous"] == 1
    assert result["paired_ref_only"] == 0


def test_counts_one_fragment_truth_collision_and_paired_bounds():
    assert tally(counts(59, 0), counts(58, 1))["tumor_one_alt_normal_no_alt_with_depth"] == 1
    result = tally(counts(299, 0), counts(298, 0))
    assert result["paired_ref_only_at_0.05"] == 1
    assert result["paired_ref_only_at_0.01"] == 0
