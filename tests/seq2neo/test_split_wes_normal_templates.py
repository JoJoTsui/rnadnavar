import sys
from collections import Counter
from pathlib import Path

import pytest

pysam = pytest.importorskip("pysam")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from split_wes_normal_templates import split_templates, template_half


def test_assignment_is_deterministic_and_read_group_aware():
    expected = [template_half("LL", "RG1", str(i)) for i in range(25)]
    assert expected == [template_half("LL", "RG1", str(i)) for i in range(25)]
    assert set(expected) == {"A", "B"}
    assert expected != [template_half("LL", "RG2", str(i)) for i in range(25)]


def test_bam_halves_preserve_all_records_and_template_membership(tmp_path):
    header = pysam.AlignmentHeader.from_references(["chr1"], [200])
    src = tmp_path / "source.bam"
    source_rows = []
    with pysam.AlignmentFile(str(src), "wb", header=header) as handle:
        for i in range(20):
            row = pysam.AlignedSegment(header)
            row.query_name = f"pair-{i // 2}"
            row.flag = 65 if i % 2 == 0 else 145
            row.reference_id = 0
            row.reference_start = i
            row.cigarstring = "5M"
            row.query_sequence = "AAAAA" if i % 2 == 0 else "CCCCC"
            row.set_tag("RG", "RG1")
            handle.write(row)
            source_rows.append(row.to_string())
    dest = {arm: tmp_path / f"{arm}.bam" for arm in ("A", "B")}
    counts = split_templates("LL", src, dest)
    names = {}
    records = Counter()
    for arm, p in dest.items():
        with pysam.AlignmentFile(str(p), "rb") as handle:
            rows = list(handle.fetch(until_eof=True))
        assert len(rows) == counts[arm]
        assert [r.reference_start for r in rows] == sorted(r.reference_start for r in rows)
        records.update(r.to_string() for r in rows)
        names[arm] = {r.query_name for r in rows}
    assert records == Counter(source_rows)
    assert names["A"].isdisjoint(names["B"])
    with pytest.raises(ValueError, match="fresh"):
        split_templates("LL", src, {"A": src, "B": tmp_path / "other.bam"})

def test_invalid_record_keeps_outputs_fresh_for_retry(tmp_path):
    header = pysam.AlignmentHeader.from_references(["chr1"], [50])
    src = tmp_path / "source.bam"
    with pysam.AlignmentFile(str(src), "wb", header=header) as handle:
        for name in ("present", "*"):
            row = pysam.AlignedSegment(header)
            row.query_name = name
            row.flag = 4
            row.query_sequence = "AAAAA"
            handle.write(row)
    dest = {half: tmp_path / f"{half}.bam" for half in ("A", "B")}
    with pytest.raises(ValueError, match="query name"):
        split_templates("LL", src, dest)
    assert not any(p.exists() for p in dest.values())
