"""Verify template collapse and distinct competing sequences on indexed BAM."""
from collections import Counter
from pathlib import Path
import sys

import pysam

SCRIPTS = Path(__file__).resolve().parents[1] / "examples" / "seq2neo" / "scripts"
sys.path.insert(0, str(SCRIPTS))
from indel_haplotype_evidence import iter_window_haplotypes, summarize_haplotypes


def test_spanning_readback_distinguishes_competing_mates(tmp_path):
    path = tmp_path / "paired.bam"
    header = {"SQ": [{"SN": "chr2", "LN": 500}], "RG": [{"ID": "a"}, {"ID": "b"}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        patterns = [
            ("alt", "a", 99, "5M1I5M", "AAAAAGAAAAA"),
            ("alt", "a", 147, "5M1I5M", "AAAAAGAAAAA"),
            ("other", "a", 99, "5M1I5M", "AAAAACAAAAA"),
            ("other", "a", 147, "5M1I5M", "AAAAATAAAAA"),
            ("other", "b", 99, "5M1I5M", "AAAAACAAAAA"),
            ("callT", "b", 99, "5M1I5M", "AAAAATAAAAA"),
            ("reference", "a", 99, "10M", "AAAAAAAAAA"),
            ("skip", "a", 99, "5M1N5M", "AAAAAAAAAA"),
            ("duplicate", "a", 99 | 1024, "5M1I5M", "AAAAAGAAAAA"),
        ]
        for name, group, flag, cigar, seq in patterns:
            r = pysam.AlignedSegment(bam.header)
            r.query_name, r.flag, r.query_sequence = name, flag, seq
            r.reference_id, r.reference_start, r.mapping_quality = 0, 5, 60
            r.cigarstring = cigar
            r.next_reference_id = 0
            r.next_reference_start = 5
            r.query_qualities = [35] * len(seq)
            r.set_tag("RG", group)
            bam.write(r)
    pysam.index(str(path))
    with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
        reports = list(iter_window_haplotypes(bam, "chr2", [(8, 14), (27, 34)]))
    assert reports == [
        ((8, 14), Counter({"AAGAAAA": 1, "AACAAAA": 1, "AATAAAA": 1, "AAAAAA": 1}), 1),
        ((27, 34), Counter(), 0),
    ]
    assert summarize_haplotypes(reports[0][1], reports[0][2], "AAAAAA", "AAGAAAA") == {
        "ref": 1, "alt": 1, "other": 2, "ambiguous": 1,
    }
