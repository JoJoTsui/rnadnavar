"""Training must stay unambiguous across every equivalent indel placement."""

import gzip

import pysam
import pytest

from scripts.seq2neo_guard_release import capture_intervals, guard_donor
from scripts.seq2neo_repeat_guard import (
    disposition,
    repeat_end,
    verify_masks,
    write_mask,
)


@pytest.fixture
def reference(tmp_path):
    path = tmp_path / "genome.fa"
    path.write_text(">chr2\nGATATATCCG\n>chr3\nCAAAA\n")
    pysam.faidx(str(path))
    with pysam.FastaFile(str(path)) as fasta:
        yield fasta


@pytest.mark.parametrize(
    ("chrom", "pos", "ref", "alt", "stop"),
    [
        ("chr2", 0, "G", "GAT", 7),
        ("chr2", 0, "GAT", "G", 7),
        ("chr2", 0, "G", "GC", 1),
        ("chr2", 0, "GATATAT", "G", 7),
        ("chr2", 6, "T", "TC", 9),
        ("chr2", 7, "C", "G", 8),
        ("chr3", 0, "C", "CA", 5),
        ("chr3", 0, "CA", "C", 5),
    ],
)
def test_full_right_shift_includes_the_anchor(reference, chrom, pos, ref, alt, stop):
    assert repeat_end(reference, chrom, pos, ref, alt) == stop


@pytest.mark.parametrize(
    ("pos", "ref", "alt"),
    [(1, "A", "ATA"), (2, "TAT", "T"), (0, "A", "AG"), (0, "G", "CT"), (0, "GA", "TC")],
)
def test_refuse_unanchored_shifted_or_mismatching_indels(reference, pos, ref, alt):
    with pytest.raises(ValueError):
        repeat_end(reference, "chr2", pos, ref, alt)


def test_shift_continues_across_fetch_boundary(tmp_path):
    path = tmp_path / "long.fa"
    path.write_text(">chr2\nC" + "TA" * 900 + "G\n")
    pysam.faidx(str(path))
    with pysam.FastaFile(str(path)) as fasta:
        assert repeat_end(fasta, "chr2", 0, "C", "CTA") == 1801


def test_overlap_is_simultaneous_including_nested_and_previously_held_neighbors():
    spans = [
        ("chr2", 0, 8),
        ("chr2", 3, 4),
        ("chr2", 6, 7),
        ("chr2", 8, 9),
        ("chr3", 1, 2),
    ]
    mask = {"chr2": [(0, 10)], "chr3": [(0, 7)]}
    assert disposition(spans, mask) == [
        "REPEAT_OVERLAP",
        "REPEAT_OVERLAP",
        "REPEAT_OVERLAP",
        ".",
        ".",
    ]


def test_capture_gap_and_exclusive_end():
    mask = {"chr2": [(0, 5), (6, 10)]}
    assert disposition([("chr2", 0, 5), ("chr2", 6, 10)], mask) == [".", "."]
    assert disposition([("chr2", 0, 7), ("chr2", 6, 7)], mask) == [
        "REPEAT_CAPTURE|REPEAT_OVERLAP",
        "REPEAT_OVERLAP",
    ]
    assert disposition([("chr3", 0, 1)], mask) == ["REPEAT_CAPTURE"]


def files(folder, rows, held, protected):
    log = folder / "ledger.tsv.gz"
    with gzip.open(log, "wt") as out:
        out.write("chrom\tpos0\tref\talt\tlabel\tdecision\treasons\tend0\n")
        for row in rows:
            out.write("\t".join(row) + "\n")
    a, b = folder / "hold.bed.gz", folder / "all.bed.gz"
    write_mask(a, held)
    write_mask(b, protected)
    return log, a, b


HOLD = ("chr2", "0", "G", "GAT", "G", "HOLD", "REPEAT_CAPTURE", "7")
KEEP = ("chr2", "7", "C", "G", "S", "KEEP", ".", "8")


def test_tabix_roundtrip_separates_positive_and_reference_masks(tmp_path):
    f = files(
        tmp_path, [HOLD, KEEP], [("chr2", 0, 7)], [("chr2", 0, 7), ("chr2", 7, 8)]
    )
    assert verify_masks(*f) == (7, 8)
    with pysam.TabixFile(str(f[2])) as bed:
        assert list(bed.fetch("chr2", 7, 8)) == ["chr2\t0\t8"]
    with pysam.TabixFile(str(f[1])) as bed:
        assert list(bed.fetch("chr2", 7, 8)) == []


@pytest.mark.parametrize(("end", "protected"), [(1, 8), (7, 7), (7, 9), (8, 8)])
def test_missing_or_excess_bases_are_errors(tmp_path, end, protected):
    f = files(tmp_path, [HOLD, KEEP], [("chr2", 0, end)], [("chr2", 0, protected)])
    with pytest.raises(ValueError):
        verify_masks(*f)


def test_no_retained_marker_in_the_shifted_suffix(tmp_path):
    collision = ("chr2", "5", "A", "C", "G", "KEEP", ".", "6")
    f = files(tmp_path, [HOLD, collision], [("chr2", 0, 7)], [("chr2", 0, 7)])
    with pytest.raises(ValueError):
        verify_masks(*f)


def test_refuse_corrupt_index(tmp_path):
    f = files(tmp_path, [HOLD, KEEP], [("chr2", 0, 7)], [("chr2", 0, 8)])
    (tmp_path / "all.bed.gz.tbi").write_bytes(b"broken")
    with pytest.raises(ValueError):
        verify_masks(*f)


def test_no_overwrite(tmp_path):
    p = tmp_path / "hold.bed.gz"
    p.write_bytes(b"existing")
    with pytest.raises(FileExistsError):
        write_mask(p, [("chr2", 0, 4)])
    assert p.read_bytes() == b"existing"


def test_guard_keeps_vcf_rows_exact_and_never_admits_a_previous_hold(
    tmp_path, reference
):
    source = tmp_path / "original.vcf.gz"
    prior = tmp_path / "previous.tsv.gz"
    bed = tmp_path / "capture.bed"
    bed.write_text("chr2\t0\t4\nchr2\t4\t10\nchr3\t0\t4\n")
    capture = capture_intervals(bed)
    assert capture["chr2"] == [(0, 10)]
    info = "TRAINING_ELIGIBLE=NO;THREE_CLASS_POLICY=separated_three_class_v2"
    keep = f"chr2\t8\t.\tC\tG\t.\tPASS\tDS_LABEL=somatic;{info}"
    with pysam.BGZFile(str(source), "w", index=None) as stream:
        stream.write(
            (
                "##fileformat=VCFv4.2\n##reference=GRCh38\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                f"chr2\t1\t.\tG\tGAT\t.\tPASS\tDS_LABEL=germline;{info}\n"
                f"chr2\t3\t.\tT\tA\t.\tPASS\tDS_LABEL=germline;{info}\n"
                f"{keep}\n"
                f"chr3\t1\t.\tC\tCA\t.\tPASS\tDS_LABEL=somatic;{info}\n"
            ).encode()
        )
    pysam.tabix_index(str(source), preset="vcf")
    with gzip.open(prior, "wt") as f:
        f.write(
            "chrom\tpos0\tref\talt\tlabel\tdecision\treasons\n"
            "chr2\t0\tG\tGAT\tG\tKEEP\t.\n"
            "chr2\t2\tT\tA\tG\tHOLD\tNORMAL_DEPTH\n"
            "chr2\t7\tC\tG\tS\tKEEP\t.\n"
            "chr3\t0\tC\tCA\tS\tKEEP\t.\n"
        )
    vcf, held, block, log = [
        tmp_path / n
        for n in ["keep.vcf.gz", "hold.bed.gz", "block.bed.gz", "log.tsv.gz"]
    ]
    counts, held_n, full_n = guard_donor(
        source, prior, reference, capture, vcf, held, block, log
    )
    assert counts["retained"] == {"Germline": 0, "Somatic": 1}
    assert (held_n, full_n) == (12, 13)
    with pysam.TabixFile(str(vcf)) as index:
        assert list(index.fetch()) == [keep]
    with gzip.open(log, "rt") as f:
        assert [r.split("\t")[6] for r in list(f)[1:]] == [
            "REPEAT_OVERLAP",
            "NORMAL_DEPTH",
            ".",
            "REPEAT_CAPTURE",
        ]


@pytest.mark.parametrize("text", ["chr2\t6\t6\n", "chr2\t5\t9\nchr2\t2\t3\n"])
def test_invalid_capture_order_fails(tmp_path, text):
    bed = tmp_path / "capture.bed"
    bed.write_text(text)
    with pytest.raises(ValueError):
        capture_intervals(bed)
