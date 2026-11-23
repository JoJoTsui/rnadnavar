from pathlib import Path
import sys

import pytest

pysam = pytest.importorskip("pysam")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_molecular_support import fragment_signature, unclipped_five_prime


def overlapping_pair():
    first, second = pysam.AlignedSegment(), pysam.AlignedSegment()
    first.query_name = second.query_name = "one-template"
    first.flag, second.flag = 99, 147
    first.reference_id = second.reference_id = 0
    first.reference_start, second.reference_start = 100, 110
    first.next_reference_id = second.next_reference_id = 0
    first.next_reference_start, second.next_reference_start = 110, 100
    first.cigarstring, second.cigarstring = "2H3S15M", "15M4S1H"
    return first, second


def test_overlapping_mates_use_clipped_strand_aware_ends():
    first, second = overlapping_pair()
    assert unclipped_five_prime(first) == 95
    assert unclipped_five_prime(second) == 129
    expected = ("library", 0, ((95, False), (129, True)))
    assert fragment_signature([first, second], "library") == expected
    assert fragment_signature([second, first], "library") == expected
    assert fragment_signature([first, second], "other_library") != expected


def test_missing_ambiguous_or_nonreciprocal_mates_remain_unresolved():
    first, second = overlapping_pair()
    assert fragment_signature([first], "library") is None
    assert fragment_signature([first, second, second], "library") is None
    assert fragment_signature([first, second], None) is None
    first.next_reference_start += 1
    assert fragment_signature([first, second], "library") is None
    first.next_reference_start -= 1
    first.mate_is_reverse = False
    assert fragment_signature([first, second], "library") is None


def test_clipping_on_three_prime_end_does_not_move_five_prime():
    first, second = overlapping_pair()
    first.cigarstring, second.cigarstring = "15M4S1H", "2H3S15M"
    assert unclipped_five_prime(first) == 100
    assert unclipped_five_prime(second) == 124
