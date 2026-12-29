"""Trace exact positive alleles across the v5 release and its DNA source."""

import gzip

import polars as pl
import pysam
import pytest

from scripts.seq2neo_refine_inputs import native_counts


def test_raw_depth_is_distinct_from_allele_sum(tmp_path):
    path = tmp_path / "native.vcf.gz"
    with pysam.BGZFile(str(path), "w", index=None) as f:
        f.write(
            b"##fileformat=VCFv4.2\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\n"
            b"chr1\t8\t.\tA\tT\t.\tPASS\t.\tDP:AD\t29:9,20\n"
            b"chr2\t9\t.\tC\tA\t.\tPASS\t.\tAD:DP:GQ\t9,8:25:42\n"
            b"chr2\t9\t.\tC\tG\t.\tRefCall\t.\tDP:AD\t25:7,9\n"
            b"chr3\t12\t.\tTC\tT\t.\tPASS\t.\tDP:AD\t20:.,9\n"
        )
    pysam.tabix_index(str(path), preset="vcf")
    keys = {("chr2", 8, "C", "A"), ("chr3", 11, "TC", "T"), ("chr1", 7, "A", "T")}
    result = native_counts(path, "T", keys)
    assert set(result) == {("chr2", 8, "C", "A"), ("chr3", 11, "TC", "T")}
    assert result["chr2", 8, "C", "A"] == ("PASS", 25, 17, 8, 42, False)
    assert result["chr3", 11, "TC", "T"][2] is None
    with pytest.raises(ValueError, match="sample"):
        native_counts(path, "N", keys)


@pytest.mark.parametrize("ref,alt", [("AC", "GT"), ("AG", "C")])
def test_unexpected_alleles_are_rejected_before_typing(tmp_path, ref, alt):
    from scripts.seq2neo_refine_inputs import labeled_rows

    source = tmp_path / "unexpected.vcf.gz"
    with gzip.open(source, "wt") as f:
        f.write(
            f"chr2\t10\t.\t{ref}\t{alt}\t.\tPASS\t"
            "DS_LABEL=somatic;TRAINING_ELIGIBLE=NO;THREE_CLASS_POLICY=separated_three_class_v2\n"
        )
    with pytest.raises(ValueError):
        list(labeled_rows(source))


def test_only_existing_positive_evidence_is_eligible(tmp_path):
    from scripts.seq2neo_refine_inputs import read_dna

    dna = tmp_path / "DNA.tsv.gz"
    with gzip.open(dna, "wt") as f:
        f.write("chrom\tpos0\tref\talt\tlabel\tsource\tcommon\tt_depth\tn_templates\n")
        f.write("chr2\t9\tA\tC\tE\tknown\t0\t27\t30\n")
        f.write("chr2\t9\tA\tT\tG\tknown\t0\t34\t29\n")
    key = ("chr2", 9, "A", "T")
    got = read_dna(dna, {key: "G"})
    assert got == {key: {"t_depth": 34, "n_templates": 29}}
    with pytest.raises(ValueError):
        read_dna(dna, {key: "S"})
    with pytest.raises(ValueError):
        read_dna(dna, {("chr2", 9, "A", "C"): "G"})


@pytest.fixture
def somatic():
    return dict(
        chrom="chr2",
        pos0=10,
        ref="A",
        alt="T",
        label="S",
        dna_primary=True,
        pass_count=2,
        caller="PASS",
        dp=20,
        ad_sum=20,
        ad_alt=3,
        old_multi=False,
        t_templates=20,
        t_hq=20,
        t_hq_alt=3,
        t_focal=3,
        t_competing=0,
        t_mixed_alt=0,
        t_unique_fragments=2,
        t_paired_orientation_min=1,
        t_clean_alt_templates=2,
        n_templates=20,
        n_hq=20,
        n_hq_alt=0,
        n_focal=0,
        n_mixed_alt=0,
        n_competing=0,
        n_clean_alt_templates=0,
    )


def test_positive_evidence_must_be_adequate_in_both_dna_libraries(somatic):
    from scripts.seq2neo_refine import classify

    germline = dict(
        somatic,
        label="G",
        caller="GERMLINE",
        pass_count=None,
        n_focal=5,
        n_hq_alt=5,
        n_clean_alt_templates=2,
    )
    for row in (germline, somatic):
        assert classify(pl.DataFrame([row]))["reasons"].item() == "."
        for k, value in [
            ("dp", 19),
            ("ad_sum", 19),
            ("ad_sum", None),
            ("ad_alt", 2),
            ("t_hq", 19),
            ("n_hq", 19),
            ("t_hq_alt", 1),
            ("t_unique_fragments", 1),
            ("t_clean_alt_templates", 1),
            ("t_paired_orientation_min", 0),
            ("old_multi", True),
            ("t_competing", 2),
            ("n_mixed_alt", 3),
        ]:
            data = pl.DataFrame([{**row, k: value}])
            assert classify(data)["reasons"].item() != ".", k
    for k, value in [("n_hq_alt", 4), ("n_focal", 3), ("n_clean_alt_templates", 1)]:
        assert classify(pl.DataFrame([{**germline, k: value}]))["reasons"].item() != "."
    for k, value in [
        ("n_hq_alt", 1),
        ("n_mixed_alt", 1),
        ("dna_primary", False),
        ("pass_count", 1),
        ("caller", "GERMLINE"),
    ]:
        assert classify(pl.DataFrame([{**somatic, k: value}]))["reasons"].item() != "."
    trace = dict(somatic, n_templates=50, n_hq=49, n_focal=1, rna_hq_alt=0)
    assert classify(pl.DataFrame([trace]))["reasons"].item() == "."
    assert (
        classify(pl.DataFrame([dict(trace, n_templates=49, rna_hq_alt=500)]))[
            "reasons"
        ].item()
        != "."
    )


def test_overlapping_positive_spans_stay_unknown_even_across_nested_edits(somatic):
    from scripts.seq2neo_refine import classify

    data = pl.from_dicts(
        [
            dict(somatic, ref="ACGACGT", alt="A"),
            dict(somatic, pos0=11),
            dict(somatic, pos0=16),
            dict(somatic, pos0=17),
            dict(somatic, chrom="chr3", pos0=11, alt="C"),
            dict(somatic, chrom="chr3", pos0=11, alt="G"),
            dict(somatic, chrom="chr4", pos0=11),
        ]
    )
    assert classify(data)["reasons"].to_list() == [
        "SPAN_OVERLAP",
        "SPAN_OVERLAP",
        "SPAN_OVERLAP",
        ".",
        "SPAN_OVERLAP",
        "SPAN_OVERLAP",
        ".",
    ]


def test_build_partitions_real_indexed_vcf_and_merges_only_held_spans(
    tmp_path, somatic
):
    from scripts.seq2neo_refine import write_partition
    from scripts.seq2neo_refine_readback import verify_partition

    source = tmp_path / "input.vcf.gz"
    target = tmp_path / "labels.vcf.gz"
    holds = tmp_path / "unknown.bed.gz"
    ledger = tmp_path / "audit.tsv.gz"
    records = [
        dict(somatic, pos0=9, ad_sum=15),
        dict(somatic, pos0=10, ref="AGT", alt="A"),
        dict(somatic, pos0=11, ref="G"),
        dict(somatic, pos0=13, rna_hq_alt=0),
        dict(somatic, pos0=14, dna_primary=False, rna_hq_alt=200),
    ]
    lines = []
    with pysam.BGZFile(str(source), "w", index=None) as f:
        f.write(b"##fileformat=VCFv4.2\n##reference=GRCh38\n")
        f.write(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in records:
            lines.append(
                f"chr2\t{int(r['pos0']) + 1}\t.\t{r['ref']}\t{r['alt']}\t.\tPASS\t"
                "DS_LABEL=somatic;TRAINING_ELIGIBLE=NO;THREE_CLASS_POLICY=separated_three_class_v2"
            )
            f.write((lines[-1] + "\n").encode())
    pysam.tabix_index(str(source), preset="vcf")
    frame = pl.from_dicts(records)
    write_partition(source, frame, target, holds, ledger)
    assert verify_partition(source, target, ledger)["retained"] == {
        "Germline": 0,
        "Somatic": 1,
    }
    with pysam.TabixFile(str(target)) as vcf, pysam.TabixFile(str(holds)) as bed:
        assert list(vcf.fetch("chr2")) == [lines[3]]
        assert list(bed.fetch("chr2")) == ["chr2\t9\t13", "chr2\t14\t15"]
        assert not list(bed.fetch("chr2", 13, 14))
    with pytest.raises(FileExistsError):
        write_partition(source, frame, target, holds, ledger)
    with pytest.raises(ValueError, match="ordered"):
        write_partition(
            source,
            frame.reverse(),
            tmp_path / "wrong.vcf.gz",
            tmp_path / "wrong.bed.gz",
            tmp_path / "wrong.tsv.gz",
        )
