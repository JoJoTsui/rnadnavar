import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_candidate_read_provenance import compare_read_views, omission_reason


def test_first_native_boundary_and_both_flanks():
    args = (True, "PASS")
    assert omission_reason((False, "low_mq"), 0, 50, False) == "low_mq"
    assert omission_reason(args, None, 50, False) == "center_coordinate_unavailable"
    for pos in (4, 45):
        assert omission_reason(args, pos, 50, True) == "insufficient_query_flank"
    for pos in (5, 44):
        assert omission_reason(args, pos, 50, True) == "eligible"
    assert omission_reason(args, 5, 50, False) == "center_invalid"


def test_only_explain_delta_when_both_archive_views_match():
    assert compare_read_views(2, 0, True, True, {"insufficient_query_flank": 2}) == "explained_encoder_exclusion"
    assert compare_read_views(2, 0, True, False, {"insufficient_query_flank": 2}) == "unresolved_archive_parity"
    assert compare_read_views(2, 0, True, True, {"insufficient_query_flank": 1}) == "unresolved_alt_delta"
    assert compare_read_views(2, 2, True, True, {"eligible": 2}) == "equal_alt_counts"


def test_delta_requires_complete_candidate_and_retained_populations():
    assert compare_read_views(5, 3, True, True, {"insufficient_query_flank": 2}) == "unresolved_alt_delta"
    assert compare_read_views(5, 3, True, True, {"eligible": 3, "insufficient_query_flank": 2}) == "explained_encoder_exclusion"
    assert compare_read_views(5, 3, True, True, {"eligible": 3, "insufficient_query_flank": 3, "low_mq": -1}) == "unresolved_alt_delta"
