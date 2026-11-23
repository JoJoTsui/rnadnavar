import sys

import pytest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_read_placement import Hit, compare_views


def hit(chrom, pos, bits, *, qend=100):
    return Hit(chrom, 1, qend, pos, pos + qend - 1, bits, str(qend))


def test_center_projection_with_gaps_and_reverse_orientation():
    h = Hit("chr1", 1, 8, 40, 33, 50, "2A-2-T3")
    assert h.subject_at(2) == 39
    assert h.subject_at(3) is None
    assert h.subject_at(4) == 38
    assert h.subject_at(6) == 35


def test_stable_competitor_requires_both_views_and_exact_source():
    local = hit("chr1", 100, 140)
    other = hit("chr2", 200, 160)
    comparison = compare_views([local, other], [local, other], 50, 100, "chr1", 149)
    assert comparison["supported"] == [(other, 249, other, 249)]
    assert not compare_views([local, other], [local], 50, 100, "chr1", 149)["supported"]
    assert not compare_views([local, other], [other], 50, 100, "chr1", 149)["supported"]


def test_trimmed_and_alternate_contig_hits_do_not_establish_competitor():
    local = hit("chr1", 100, 140)
    trimmed = hit("chr2", 200, 160, qend=89)
    alternate = hit("chr7_KI270803v1_alt", 400, 160)
    comparison = compare_views([local, trimmed, alternate], [local, alternate], 50, 100, "chr1", 149)
    assert comparison["original_alt_contig"] == [(alternate, 449)]
    assert comparison["original_primary"] == comparison["supported"] == []

@pytest.mark.parametrize("trace", ["40!60", "99", "40A-59"])
def test_reject_malformed_or_inconsistent_trace(trace):
    with pytest.raises(ValueError, match="traceback"):
        Hit("chr1", 1, 100, 1, 100, 140, trace)
