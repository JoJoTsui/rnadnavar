"""Compare batched counts to the existing pysam template observer."""
import sys
from pathlib import Path

import pysam

SCRIPTS = Path(__file__).resolve().parents[1] / "examples" / "seq2neo" / "scripts"
sys.path.insert(0, str(SCRIPTS))
from batch_wes_template_observations import iter_template_observations
from review_wes_alt2_templates import template_observations


def write_bam(path):
    header = {"SQ": [{"SN": "chr2", "LN": 2000}], "RG": [{"ID": "a"}, {"ID": "b"}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        reads = [
            ("pair", "a", 99, 10, "6M1I5M", 12, 60),
            ("pair", "a", 147, 11, "5M1D6M", 11, 60),
            ("pair", "b", 99, 12, "2S8M", 10, 60),
            ("duplicate", "b", 99 | 1024, 13, "9M", 9, 60),
            ("low_mapq", "a", 99, 14, "8M", 8, 19),
            ("second_block", "a", 147, 325, "10M", 10, 60),
        ]
        for name, group, flag, start, cigar, length, mapq in reads:
            read = pysam.AlignedSegment(bam.header)
            read.query_name = name
            read.query_sequence = "ACACACACACAC"[:length]
            read.flag = flag
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = mapq
            read.cigarstring = cigar
            read.next_reference_id = 0
            read.next_reference_start = start
            read.query_qualities = [30, 10] + [30] * (length - 2)
            read.set_tag("RG", group)
            bam.write(read)
    pysam.index(str(path))


def test_matches_legacy_at_real_cigar_gaps(tmp_path):
    path = tmp_path / "paired.bam"
    write_bam(path)
    positions = [10, 11, 12, 13, 14, 15, 16, 17, 20, 21, 22, 329, 700]
    with pysam.AlignmentFile(str(path), require_index=True) as bam:
        expected = {pos: template_observations(bam, "chr2", pos) for pos in positions}
        result = dict(iter_template_observations(bam, "chr2", positions, max_gap=10))
    assert result == expected
    assert result[700] == {}
    assert any(len(obs) == 2 for obs in result[13].values())
    assert any(set(templates) >= {("a", "pair"), ("b", "pair")} for templates in result.values())


def test_empty_input_never_looks_up_a_contig():
    assert list(iter_template_observations(None, "missing", [])) == []
