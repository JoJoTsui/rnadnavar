"""Boundaries that differ between a full training release and experiment replay."""

from pathlib import Path

import pysam
import pytest

from scripts.evosomatic_formal import (
    VERSION,
    build_seq2neo_evidence,
    capture_truth,
    write_castle_panel,
)
from scripts.evosomatic_formal_cvc import (
    Supervision,
    configuration,
    projected_label,
)
from scripts.evosomatic_formal_manifest import manifest, run_lists
from scripts.evosomatic_inputs import save, sha256
from scripts.seq2neo_cvc import configuration as replay_config


def compressed(path, content, preset):
    with pysam.BGZFile(str(path), "w", index=None) as f:
        f.write(content.encode())
    pysam.tabix_index(str(path), preset=preset)
    return path


def test_seq2neo_keeps_full_ref_and_exact_primary_negatives_only(tmp_path):
    rows = [
        (1, "A", "T", "Reference"),
        (2, "A", "T", "Reference"),
        (2, "AC", "A", "Somatic"),
        (3, "C", "G", "Reference"),
        (5, "CA", "C", "Germline"),
        (6, "A", "G", "Reference"),
        (8, "A", "C", "Germline"),
        (9, "A", "G", "Reference"),
    ]
    header = "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=10>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    status = "TRAINING_ELIGIBLE=NO;THREE_CLASS_POLICY=separated_three_class_v2"
    primary = compressed(
        tmp_path / "source.vcf.gz",
        header
        + "".join(
            f"chr2\t{pos}\t.\t{ref}\t{alt}\t.\t{label}\t{status}\n"
            for pos, ref, alt, label in rows
        ),
        "vcf",
    )
    out = tmp_path / "eligible.bed.gz"
    stats = build_seq2neo_evidence(primary, out, {"chr2": [(0, 5), (7, 9)]})
    with pysam.TabixFile(str(out)) as tabix:
        assert list(tabix.fetch()) == ["chr2\t0\t1\tA\tT", "chr2\t8\t9\tA\tG"]
    assert stats["outside_capture"] == 1 and stats["positive_overlap"] == 2
    assert stats["eligible"] == 2


def test_castle_truth_and_reference_permissions_remain_separate(tmp_path):
    from types import SimpleNamespace
    from typing import NamedTuple

    class Key(NamedTuple):
        pos: int
        ref: str
        alt: str

    truth = SimpleNamespace(
        seq="AACGTCTA",
        variants={Key(2, "C", "A"): 2, Key(5, "C", "T"): 1},
        mask=bytearray([1, 1, 2, 2, 0, 2, 1, 1]),
    )
    # CASTLE supplies some disjoint intervals in reverse order.
    record = write_castle_panel(tmp_path, "chr2", [(5, 8), (0, 4)], truth)
    with pysam.VariantFile(str(tmp_path / record["truth_vcf"])) as v:
        assert [(r.pos, r.info["DS_LABEL"], list(r.filter)) for r in v.fetch()] == [
            (3, "somatic", ["PASS"]),
            (6, "germline", ["PASS"]),
        ]
    with pysam.TabixFile(str(tmp_path / record["reference_bed"])) as b:
        assert list(b.fetch()) == ["chr2\t0\t2", "chr2\t6\t8"]
    assert (tmp_path / record["bed"]).read_text() == "chr2\t0\t4\nchr2\t5\t8\n"
    assert record["discovery_bases"] == 7


def test_high_depth_seq2neo_keeps_discovery_and_truth_policy(tmp_path):
    sample = {
        "sample_id": "A",
        "origin": "seq2neo",
        "alignments": {
            role: {"bam": role, "bai": role + ".bai"}
            for role in ("normal_dna", "tumor_dna", "tumor_rna")
        },
        "truth_vcf": "truth.vcf.gz",
        "truth_vcf_sha256": "f" * 64,
    }
    bounds = set()
    for operation in ("train", "call"):
        for mode in ("dna_rna", "dna_only"):
            args = (
                tmp_path,
                sample,
                {"fasta": "GRCh38.fa"},
                tmp_path / "region.bed",
                operation,
                mode,
            )
            actual = configuration(*args)
            original = replay_config(*args)
            bounds.add(actual["limits"].pop("max_depth_per_sample"))
            assert original["limits"].pop("max_depth_per_sample") == 10_000
            assert actual == original
    # A real chr20 Somatic insertion aborted at the replay limit. The highest
    # unfiltered alignment span count on that RNA chromosome was 151,101.
    assert len(bounds) == 1 and min(bounds) >= 151_101


def test_formal_train_retains_seeded_variants_independently_of_call():
    key = ("chr2", 3, "C", "A")
    assert projected_label(key, 2, True, {key: 2}, False) == 2
    assert projected_label(key, 2, False, {key: 2}, False) is None
    assert projected_label(key, 0, True, {}, True) == 0
    assert projected_label(key, 0, True, {}, False) is None
    assert projected_label(key, 0, True, {key: 2}, True) is None
    with pytest.raises(ValueError, match="truth"):
        projected_label(key, 1, True, {key: 2}, False)


def test_mixed_readback_filters_full_ref_and_excludes_alternative_alleles(tmp_path):
    source = compressed(
        tmp_path / "all.vcf.gz",
        (
            "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=12>\n"
            '##INFO=<ID=DS_LABEL,Number=1,Type=String,Description="Label">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr2\t3\t.\tA\tC\t.\tPASS\tDS_LABEL=somatic\n"
            "chr2\t5\t.\tGC\tG\t.\tPASS\tDS_LABEL=germline\n"
        ),
        "vcf",
    )
    truth = tmp_path / "admitted.vcf.gz"
    assert capture_truth(source, truth, {"chr2": [(2, 5)]}) == {"Somatic": 1}
    evidence = compressed(tmp_path / "exact.bed.gz", "chr2\t3\t4\tT\tA\n", "bed")
    save(
        tmp_path / "INDEX.json",
        {"version": VERSION, "sha256": {p.name: sha256(p) for p in tmp_path.iterdir()}},
    )
    panel = {
        "origin": "seq2neo",
        "truth_vcf": truth.name,
        "reference_bed": evidence.name,
    }
    projection = Supervision(tmp_path, panel, "chr2")
    assert projection.label(("chr2", 3, "A", "C"), 2, True) == 2
    assert projection.label(("chr2", 4, "T", "A"), 0, True) == 0
    assert projection.label(("chr2", 4, "T", "C"), 0, True) is None
    assert projection.label(("chr2", 4, "T", "A"), 0, False) is None
    with pytest.raises(ValueError, match="truth"):
        projection.label(("chr2", 5, "GC", "G"), 1, True)
    with pytest.raises(ValueError, match="concrete"):
        projection.label(("chr2", 4, "T", "."), 0, True)
    evidence.write_bytes(b"truncated")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        Supervision(tmp_path, panel, "chr2")


def test_mixed_truth_forbids_a_reference_seed(tmp_path):
    source = compressed(
        tmp_path / "bad.vcf.gz",
        (
            "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=12>\n"
            '##INFO=<ID=DS_LABEL,Number=1,Type=String,Description="Label">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr2\t3\t.\tA\tC\t.\tPASS\tDS_LABEL=reference\n"
        ),
        "vcf",
    )
    with pytest.raises(ValueError, match="Unexpected Seq2Neo variant class"):
        capture_truth(source, tmp_path / "truth.vcf.gz", {"chr2": [(1, 7)]})


def test_manifest_checks_the_sample_list_and_source_digest(tmp_path):
    path = tmp_path / "castle.json"
    save(path, {"lines": {}})
    save(
        tmp_path / "INDEX.json",
        {
            "version": VERSION,
            "assembly": "GRCh38",
            "castle": path.name,
            "sha256": {path.name: sha256(path)},
        },
    )
    with pytest.raises(ValueError, match="CASTLE source changed"):
        manifest(tmp_path)
    path.write_text("changed")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        manifest(tmp_path)


def test_run_lists_assign_each_view_once_and_keep_report_donors_out_of_training():
    castle = {"origin": "castle", "sample_id": "line", "validation_fold": 2}
    train = {
        "origin": "seq2neo",
        "split": "train",
        "sample_id": "a",
        "selection_fold": 1,
    }
    report = {
        "origin": "seq2neo",
        "split": "valid",
        "sample_id": "b",
        "selection_fold": None,
    }
    paired = ("dna_only", "dna_rna")
    records = [
        (Path("castle/line/chr2"), castle, ("dna_only",)),
        (Path("seq2neo/train/a"), train, paired),
        (Path("seq2neo/valid/b"), report, paired),
    ]
    lists = run_lists(records)
    assert lists["castle_dna"] == [
        {"panel": "castle/line/chr2", "fold": 2, "modality": "dna_only"}
    ]
    assert lists["seq2neo_train"] == [
        {"panel": "seq2neo/train/a", "fold": 1, "modality": "dna_rna"}
    ]
    assert lists["seq2neo_report_only"] == [
        {"panel": "seq2neo/valid/b", "fold": None, "modality": "dna_rna"}
    ]
    with pytest.raises(ValueError, match="Duplicate"):
        run_lists(
            records + [(Path("seq2neo/train/b"), {**train, "sample_id": "b"}, paired)]
        )
    with pytest.raises(ValueError, match="split"):
        run_lists([(Path("seq2neo/test/c"), {**train, "split": "test"}, paired)])
