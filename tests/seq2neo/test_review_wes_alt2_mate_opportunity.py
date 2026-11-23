"""Verify the opt-in mate opportunity recount of the template review."""

import sys
from pathlib import Path

import pytest

pysam = pytest.importorskip("pysam")

SCRIPTS = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from review_wes_alt2_templates import (  # noqa: E402
    METRICS,
    collect,
)

SITE = 9
CHROM = "chr2"
ALT = "C"


def write_bam(root, records):
    path = root / "tumor.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CHROM, "LN": 200}],
        "RG": [{"ID": "fixture-a"}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for name, flag, start, mate_start, base in sorted(
            records, key=lambda record: record[2]
        ):
            read = pysam.AlignedSegment()
            read.query_name = name
            read.flag = flag
            read.reference_id = read.next_reference_id = 0
            read.reference_start = start
            read.next_reference_start = mate_start
            read.mapping_quality = 60
            read.cigarstring = "40M"
            read.query_sequence = base + "A" * 39
            read.query_qualities = [40] * 40
            read.set_tag("RG", "fixture-a")
            bam.write(read)
    pysam.index(str(path))
    return path


def case(tmp_path):
    records = [
        # both mates observed at the site and both carry the ALT
        ("t1", 99, SITE, SITE, ALT),
        ("t1", 147, SITE, SITE, ALT),
        # both mates observed, ALT on one mate and another usable base on the
        # other mate
        ("t2", 99, SITE, SITE, ALT),
        ("t2", 147, SITE, SITE, "A"),
        # only one mate observed at the site
        ("t3", 99, SITE, 60, ALT),
        ("t3", 147, 60, SITE, "A"),
        # no ALT anywhere
        ("t4", 99, SITE, SITE, "A"),
        ("t4", 147, SITE, SITE, "A"),
    ]
    return write_bam(tmp_path, records)


def test_legacy_output_contract_is_unchanged(tmp_path):
    path = case(tmp_path)
    with pysam.AlignmentFile(str(path), "rb") as bam:
        legacy = collect(bam, CHROM, SITE, ALT)
    assert set(legacy) == {"status", *METRICS}
    assert legacy["alt_templates"] == 3
    assert legacy["both_alt_mates_templates"] == 1
    assert legacy["conflicting_templates"] == 1


def test_opt_in_mate_opportunity_measurement(tmp_path):
    path = case(tmp_path)
    with pysam.AlignmentFile(str(path), "rb") as bam:
        legacy = collect(bam, CHROM, SITE, ALT)
        measured = collect(bam, CHROM, SITE, ALT, include_mate_opportunity=True)
    assert measured["dual_mate_alt_templates"] == 2
    assert measured["discordant_alt_mate_templates"] == 1
    assert measured["alt_templates"] == legacy["alt_templates"]
    assert measured["both_alt_mates_templates"] == legacy["both_alt_mates_templates"]
    assert measured["conflicting_templates"] == legacy["conflicting_templates"]
    for field in METRICS:
        assert measured[field] == legacy[field]


def test_opt_in_reports_missing_mate_opportunity(tmp_path):
    path = case(tmp_path)
    with pysam.AlignmentFile(str(path), "rb") as bam:
        measured = collect(bam, CHROM, 150, ALT, include_mate_opportunity=True)
    assert measured["status"] == "no_usable_base"
    assert measured["dual_mate_alt_templates"] == ""
    assert measured["discordant_alt_mate_templates"] == ""


def test_opposite_mate_conflict_when_both_ordinals_also_have_alt(tmp_path):
    path = write_bam(tmp_path, [
        ("t1", 99, SITE, SITE, ALT),
        ("t1", 147, SITE, SITE, ALT),
        ("t1", 147, SITE, SITE, "A"),
    ])
    with pysam.AlignmentFile(str(path), "rb") as bam:
        measured = collect(bam, CHROM, SITE, ALT, include_mate_opportunity=True)
    assert measured["dual_mate_alt_templates"] == 1
    assert measured["discordant_alt_mate_templates"] == 1
