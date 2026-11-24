from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_rna_mate_states import summarize_alt_templates


def test_exact_reciprocal_pairs_keep_the_alt_mate_direction():
    first, second = (1, 10), (1, 20)
    groups = {
        "alt_on_read2": [("REF", 1, first, second), ("ALT", 2, second, first)],
        "alt_on_read1": [("ALT", 1, first, second), ("REF", 2, second, first)],
        "single": [("ALT", 0, first, None)],
        "ref": [("REF", 1, first, second)],
    }
    assert summarize_alt_templates(groups) == {
        "alt_bearing": 3, "alt_only": 1, "reciprocal_mixed": 2,
        "reciprocal_mixed_alt_read2": 1, "other_alt_bearing": 0,
    }


def test_missing_mate_locations_and_extra_alignments_stay_other():
    first, second = (1, 10), (1, 20)
    ref = ("REF", 1, first, second)
    alt = ("ALT", 2, second, first)
    groups = {
        "extra": [ref, alt, alt],
        "missing": [("REF", 1, None, None), ("ALT", 2, None, None)],
        "wrong_mate_start": [ref, ("ALT", 2, second, (1, 99))],
    }
    counts = summarize_alt_templates(groups)
    assert counts["alt_bearing"] == counts["other_alt_bearing"] == 3
    assert counts["reciprocal_mixed"] == counts["alt_only"] == 0
