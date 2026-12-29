"""Release and supervision checks for the Seq2Neo mixed input package."""

import pysam
import pytest

from scripts.evosomatic_inputs import (
    QUALITY_SHA,
    capture_intervals,
    covered,
    discovery_inputs,
    dna_sources,
    export_roster,
    rna_input,
    save,
    sha256,
    write_truth,
)
from scripts.prepare_seq2neo_rna import prepare_bam
from scripts.seq2neo_cvc import configuration, project

FLAGS = "TRAINING_ELIGIBLE=NO;THREE_CLASS_POLICY=separated_three_class_v2"


def test_low_coverage_part_uses_its_r11_donor_and_wes_keeps_held_chromosomes(tmp_path):
    for tag, donor in (("Low1437", "H1437"), ("Low2009", "H2009")):
        assert list(dna_sources(tmp_path, tag)) == [
            tmp_path / "round11-dna-v1/discovery" / donor
        ]
    assert [p.name for p in dna_sources(tmp_path, "WesDev")] == ["chr21", "chr22"]
    assert [p.name for p in dna_sources(tmp_path, "WES")] == [
        f"chr{i}" for i in range(2, 21)
    ]


def test_full_allele_must_fit_capture_after_merging_adjacent_bed_intervals(tmp_path):
    bed = tmp_path / "capture.bed"
    bed.write_text("chr2\t1\t3\nchr2\t3\t4\nchr2\t5\t9\n")
    spans = capture_intervals(bed)
    assert covered(spans, "chr2", 3, "AC")
    assert not covered(spans, "chr2", 4, "AC")
    assert not covered(spans, "chr2", 1, "T")
    assert not covered(spans, "chr1", 4, "T")


def test_rna_derivative_keeps_split_reads_and_preserves_input(tmp_path):
    header = {"SQ": [{"SN": "chr2", "LN": 100}, {"SN": "chr21", "LN": 100}]}
    src = tmp_path / "rna.bam"
    with pysam.AlignmentFile(str(src), "wb", header=header) as bam:
        for i, (chrom, mq) in enumerate([(0, 255), (0, 3), (1, 255)]):
            r = pysam.AlignedSegment(bam.header)
            r.query_name, r.query_sequence = str(i), "ACGT"
            r.reference_id, r.reference_start = chrom, 2
            r.mapping_quality, r.cigarstring = mq, "2M3N2M"
            bam.write(r)
    pysam.index(str(src))

    def normalize(read, *, rna):
        from copy import copy

        out = copy(read)
        if rna and read.mapping_quality == 255:
            out.mapping_quality = 60
        return out

    out = tmp_path / "derived.bam"
    rec = prepare_bam(src, out, ["chr2"], normalize)
    assert rec["normalized"] == 1
    with pysam.AlignmentFile(str(out), "rb", require_index=True) as bam:
        assert [(r.mapping_quality, r.cigarstring) for r in bam.fetch()] == [
            (60, "2M3N2M"),
            (3, "2M3N2M"),
        ]
    with pysam.AlignmentFile(str(src), "rb") as bam:
        assert [r.mapping_quality for r in bam.fetch()] == [255, 3, 255]


def test_rna_receipt_binds_split_input_index_and_derived_chromosomes(tmp_path):
    bam = tmp_path / "tumor_rna.bam"
    header = {"SQ": [{"SN": "chr2", "LN": 100}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as f:
        r = pysam.AlignedSegment(f.header)
        r.query_name, r.query_sequence = "r", "ACGT"
        r.reference_id, r.reference_start = 0, 2
        r.mapping_quality, r.cigarstring = 60, "4M"
        f.write(r)
    pysam.index(str(bam))
    original = {"bam": "original.bam", "bam_bytes": 512, "bai_sha256": "a" * 64}
    receipt = {
        "sample_id": "S",
        "split": "train",
        "counts": {"chr2": 1},
        "source": original["bam"],
        "source_bytes": original["bam_bytes"],
        "source_bai_sha256": original["bai_sha256"],
        "policy_sha256": QUALITY_SHA,
        "normalized": 1,
        "quality_policy": "STAR",
        "bam_sha256": sha256(bam),
        "bai_sha256": sha256(tmp_path / "tumor_rna.bam.bai"),
    }
    save(tmp_path / "receipt.json", receipt)
    assert rna_input(tmp_path, original, "S", "train", ["chr2"])["records"] == 1
    for change in (
        {"split": "valid"},
        {"counts": {"chr2": 2}},
        {"normalized": 2},
        {"source_bai_sha256": "b" * 64},
        {"policy_sha256": "b" * 64},
    ):
        save(tmp_path / "receipt.json", receipt | change)
        with pytest.raises(ValueError):
            rna_input(tmp_path, original, "S", "train", ["chr2"])


def test_call_is_truth_free_and_training_uses_paired_discovery_thresholds(tmp_path):
    roles = ("tumor_rna", "normal_dna", "tumor_dna")
    sample = {
        "sample_id": "S",
        "alignments": {r: {"bam": r, "bai": r + ".bai"} for r in roles},
        "truth_vcf": "truth.vcf.gz",
        "truth_vcf_sha256": "f" * 64,
    }
    args = tmp_path, sample, {"fasta": "GRCh38.fa"}, tmp_path / "region.bed"
    call = configuration(*args, "call", "dna_rna")
    train = configuration(*args, "train", "dna_rna")
    dna = configuration(*args, "call", "dna_only")
    assert "training" not in call
    assert call["regions"] == train["regions"] == dna["regions"]
    assert call["samples"] == train["samples"] and len(call["samples"]) == 3
    assert {s["role"] for s in dna["samples"]} == {"normal_dna", "tumor_dna"}
    assert train["training"]["reference_policy"] == "discovery_absence"
    assert train["training"]["training_random_emit_ref_sites"] == 0
    assert call["limits"]["normal_evidence_filter"] == "wes_half_v1"
    assert train["limits"]["training_candidate"]["min_fraction_snp"] == 0.029
    assert train["limits"]["training_candidate"]["min_fraction_indel"] == 0.05
    assert train["limits"]["training_candidate"]["max_non_target_fraction_indel"] == 0.5


def test_discovered_reference_requires_review_and_positive_span_veto(tmp_path):
    source, fasta = fixture(
        tmp_path,
        [
            (1, "A", "T", "Reference"),
            (2, "C", "T", "Somatic"),
            (4, "TA", "T", "Germline"),
            (5, "A", "T", "Reference"),
        ],
    )
    fasta.close()
    ref = ("chr2", 1, "A", "T")
    unknown = ("chr2", 1, "A", "C")
    som = ("chr2", 2, "C", "T")
    germ = ("chr2", 4, "TA", "T")
    overlap = ("chr2", 5, "A", "T")
    missing = ("chr2", 6, "C", "T")
    spans = {"chr2": [(0, 8)]}
    result = project(
        source,
        [ref, unknown, som, overlap, missing],
        [(ref, 0), (unknown, 0), (som, 2), (germ, 1), (overlap, 0)],
        spans,
    )
    assert result == {ref: 0, unknown: None, som: 2, overlap: None, missing: None}
    with pytest.raises(ValueError):
        project(source, [som], [(som, 1)], spans)
    with pytest.raises(ValueError):
        project(source, [som, som], [(som, 2)], spans)
    with pytest.raises(ValueError):
        project(source, [ref], [(ref, 0), (ref, 0)], spans)
    assert project(source, [germ], [(germ, 1)], {"chr2": [(0, 4)]}) == {germ: None}


def fixture(tmp_path, records):
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr2\nACGTACGT\n>chr21\nCC\n")
    pysam.faidx(str(fasta))
    source = tmp_path / "primary.vcf.gz"
    with pysam.BGZFile(str(source), "w", index=None) as f:
        f.write(
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        )
        for pos, ref, alt, label in records:
            f.write(f"chr2\t{pos}\t.\t{ref}\t{alt}\t.\t{label}\t{FLAGS}\n".encode())
    pysam.tabix_index(str(source), preset="vcf")
    return source, pysam.FastaFile(str(fasta))


def test_truth_has_only_reviewed_variants_in_cvc_format(tmp_path):
    source, fasta = fixture(
        tmp_path,
        [
            (1, "A", "T", "Reference"),
            (2, "C", "T", "Somatic"),
            (4, "TA", "T", "Germline"),
        ],
    )
    out = tmp_path / "truth.vcf.gz"
    with fasta:
        counts = write_truth(source, out, ["chr2"], fasta)
    assert counts == {"Reference": 1, "Germline": 1, "Somatic": 1}
    with pysam.VariantFile(str(out)) as f:
        rows = list(f.fetch("chr2"))
        assert [
            (v.pos, v.ref, v.alts, list(v.filter), v.info["DS_LABEL"]) for v in rows
        ] == [
            (2, "C", ("T",), ["PASS"], "somatic"),
            (4, "TA", ("T",), ["PASS"], "germline"),
        ]
        assert all(v.info["TRAINING_ELIGIBLE"] == "NO" for v in rows)


def test_dna_discovery_freezes_truth_and_bed_and_reuses_the_bam_roles(tmp_path):
    original, fasta = fixture(tmp_path, [(2, "C", "T", "Somatic")])
    truth = tmp_path / "local.vcf.gz"
    with fasta:
        write_truth(original, truth, ["chr2"], fasta)
    bed = tmp_path / "core.bed"
    bed.write_text("chr2\t0\t8\n")
    samples, pins = [], []
    for role, name in [("normal_dna", "normal-A"), ("tumor_dna", "tumor-A")]:
        bam = tmp_path / f"{name}.bam"
        with pysam.AlignmentFile(
            str(bam), "wb", header={"SQ": [{"SN": "chr2", "LN": 8}]}
        ):
            pass
        pysam.index(str(bam))
        s = {"sample_id": name, "role": role, "bam": str(bam), "bai": str(bam) + ".bai"}
        samples.append(s)
        for kind in ("bam", "bai"):
            pins.append(
                {
                    "sample_id": name,
                    "kind": kind,
                    "sha256": sha256(
                        bam if kind == "bam" else tmp_path / f"{name}.bam.bai"
                    ),
                }
            )
    train = tmp_path / "train.json"
    save(
        train,
        {
            "regions": {"sources": [{"path": str(bed)}]},
            "training": {"truth_vcf": str(truth)},
            "samples": samples,
        },
    )
    save(
        tmp_path / "complete.json",
        {
            "train": {"source_config_sha256": sha256(train)},
            "inputs": pins,
            "bed": sha256(bed),
            "training_truth": sha256(truth),
        },
    )
    out = tmp_path / "release"
    row = discovery_inputs(tmp_path, out, "WES-chr2")
    assert (out / row["bed"]).read_bytes() == bed.read_bytes()
    assert (out / row["truth_vcf"]).read_bytes() == truth.read_bytes()
    assert row["class_counts"] == {"Somatic": 1}
    with pysam.VariantFile(str(out / row["truth_vcf"])) as f:
        assert [(v.pos, v.info["DS_LABEL"]) for v in f.fetch("chr2")] == [
            (2, "somatic")
        ]
    for op in ("train", "call"):
        cfg = configuration(
            out, row, {"fasta": "GRCh38.fa"}, out / row["bed"], op, "dna_only"
        )
        assert cfg["samples"] == samples
        assert ("training" in cfg) == (op == "train")
    bed.write_text("chr2\t2\t4\n")
    with pytest.raises(ValueError, match="Checksum"):
        discovery_inputs(tmp_path, tmp_path / "changed", "WES-chr2")


@pytest.mark.parametrize(
    "chromosomes,records",
    [
        (["chr21"], [(1, "A", "C", "Germline")]),
        (["chr2"], [(1, "G", "C", "Somatic")]),
        (["chr2"], [(1, "A", ".", "Reference"), (2, "C", "G", "NoConsensus")]),
        (["chr2"], [(1, "A", "C", "Germline"), (1, "A", "C", "Somatic")]),
    ],
)
def test_truth_refuses_wrong_split_ref_unknown_or_ambiguous_labels(
    tmp_path, chromosomes, records
):
    source, fasta = fixture(tmp_path, records)
    with fasta, pytest.raises(ValueError):
        write_truth(source, tmp_path / "truth.vcf.gz", chromosomes, fasta)


def test_dna_replay_keeps_exact_post_discovery_labels_and_row_order(tmp_path):
    import numpy as np

    archive = tmp_path / "part.npz"
    np.savez(
        archive,
        donor=["H1437"] * 2,
        keys=["chr3\t6\tA\tC", "chr2\t1\tT\tTA"],
        label=[0, 2],
    )
    output = tmp_path / "labels.tsv.gz"
    assert export_roster(archive, output, ["chr2", "chr3"]) == {
        "Reference": 1,
        "Somatic": 1,
    }
    with pysam.BGZFile(str(output), "r", index=None) as f:
        assert f.read().decode().splitlines()[1:] == [
            "H1437\tchr3\t6\tA\tC\tReference",
            "H1437\tchr2\t1\tT\tTA\tSomatic",
        ]
    with pytest.raises(ValueError):
        export_roster(archive, tmp_path / "held.tsv.gz", ["chr21"])
