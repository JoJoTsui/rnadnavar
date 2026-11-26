from pathlib import Path
import sys

import polars as pl
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from publish_wes_pseudo_labels import CLASSES, KEY, LOGITS, assign

CANDIDATES = pl.DataFrame({
    "chrom": ["chr2"] * 4, "pos": [1, 2, 3, 4], "ref": ["A"] * 4, "alt": ["C"] * 4,
    "weak_target": ["Somatic", None, None, None],
    "native_caller_filter": ["RefCall", "GERMLINE", "RefCall", None],
})
TEACHER = pl.DataFrame({
    "chrom": ["chr2"], "pos": [4], "ref": ["A"], "alt": ["C"],
    "logit_reference": [-1.0], "logit_germline": [0.0], "logit_somatic": [2.0],
})


def test_retained_native_and_frozen_teacher_precedence():
    result = assign(CANDIDATES, TEACHER).sort("pos")
    assert result["pseudo_target"].to_list() == ["Somatic", "Germline", "Reference", "Somatic"]
    assert result["pseudo_source"].to_list() == [
        "retained_weak", "native_caller_only", "native_caller_only", "frozen_teacher"]
    assert set(result["pseudo_target"]) <= set(CLASSES)
    assert result["teacher_max_softmax"][-1] == pytest.approx(0.843795, abs=1e-6)


@pytest.mark.parametrize("bad", [
    TEACHER.head(0),
    pl.concat([TEACHER, TEACHER]),
    TEACHER.with_columns(pl.lit(5).cast(pl.Int64).alias("pos")),
    TEACHER.with_columns(pl.lit(float("nan")).alias(LOGITS[0])),
    TEACHER.with_columns(pl.lit(None).cast(pl.Float64).alias(LOGITS[1])),
])
def test_missing_extra_duplicate_or_invalid_teacher_scores_fail(bad):
    with pytest.raises(ValueError, match="exact unknown population"):
        assign(CANDIDATES, bad)


def test_no_teacher_rows_needed_when_all_targets_known():
    assert assign(CANDIDATES.head(3), TEACHER.head(0)).height == 3
    assert assign(CANDIDATES.head(3), TEACHER.head(0)).select(KEY).n_unique() == 3


def test_indexed_vcf_contains_standard_filter_and_pseudo_source(tmp_path):
    import pysam

    from publish_wes_pseudo_labels import write_vcf

    original = tmp_path / "stage.vcf"
    original.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr2,length=100>\n"
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    path = tmp_path / "labels.vcf.gz"
    write_vcf(path, original, assign(CANDIDATES, TEACHER))
    assert (tmp_path / "labels.vcf.gz.tbi").is_file()
    with pysam.VariantFile(str(path)) as vcf:
        records = list(vcf.fetch("chr2"))
    assert [next(iter(row.filter)) for row in records] == ["Somatic", "Germline", "Reference", "Somatic"]
    assert records[-1].info["PSEUDO_SOURCE"] == "frozen_teacher"


def test_exact_teacher_logit_tie_uses_pinned_class_order():
    tied = TEACHER.with_columns(pl.lit(1.0).alias(LOGITS[0]),
                                pl.lit(2.0).alias(LOGITS[1]),
                                pl.lit(2.0).alias(LOGITS[2]))
    assert assign(CANDIDATES, tied).filter(pl.col("pos") == 4)["pseudo_target"].item() == "Germline"


@pytest.mark.parametrize("wrong_sample", [False, True])
def test_publication_freeze_and_atomic_handoff(tmp_path, wrong_sample):
    from argparse import Namespace
    import json

    import pysam

    from publish_wes_pseudo_labels import digest, run

    def dump(path, payload):
        path.write_text(json.dumps(payload))
        return path

    sample = "s1"
    candidates = tmp_path / "candidates"
    candidates.mkdir()
    teacher = tmp_path / "teacher"
    teacher.mkdir()
    vcf = candidates / "s1.vcf.gz"
    with pysam.BGZFile(str(vcf), "w") as stream:
        stream.write(b"##fileformat=VCFv4.2\n##contig=<ID=chr2,length=100>\n"
                     b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos in range(1, 5):
            stream.write(f"chr2\t{pos}\t.\tA\tC\t.\t.\t.\n".encode())
    source = dump(candidates / "s1.json", {"sample_id": sample, "candidate_count": 4,
                                         "sample": {"sample_id": sample}, "vcf_sha256": digest(vcf)})
    stage = dump(candidates / "complete.json", {"receipts": {sample: digest(source)}})
    cohort = dump(tmp_path / "cohort.json", {
        "status": "COMPLETE", "candidate_cohort_sha256": digest(stage), "samples": 1,
        "total_sites": 4, "stages": [{"sample": sample, "candidate_input_sha256": digest(source),
                                      "sites": 4}],
    })
    table = tmp_path / "s1.parquet"
    CANDIDATES.with_columns(pl.lit("s2" if wrong_sample else sample).alias("sample_id"),
                            pl.lit("SNV").alias("kind")).write_parquet(table)
    ledger = dump(tmp_path / "ledger.json", {
        "tensor_receipt_sha256": digest(cohort), "candidate_manifest_sha256": digest(stage),
        "reference": "GRCh38", "weak_targets": 1, "unresolved_by_native_caller_filter": {"absent": 1},
        "sample_ledgers": {sample: {"path": table.name, "sha256": digest(table), "rows": 4}},
    })
    scores = teacher / "s1.parquet"
    TEACHER.write_parquet(scores)
    dump(teacher / "s1.json", {
        "sample": sample, "rows": 1, "table_sha256": digest(scores),
        "candidate_ledger_sha256": digest(table),
        "inputs": {"candidate_ledger": digest(ledger), "cohort": digest(cohort),
                   "checkpoint": "checkpoint", "bundle": "bundle", "evosomatic_revision": "rev"},
    })
    output = tmp_path / "published"
    config = Namespace(ledger=ledger, cohort=cohort, teacher=teacher, candidates=candidates,
                       output=output, checkpoint_sha256="checkpoint", bundle_sha256="bundle",
                       evosomatic_revision="rev")
    if wrong_sample:
        with pytest.raises(ValueError, match="different sample"):
            run(config)
        assert not output.exists()
    else:
        run(config)
        receipt = json.loads((output / "full-pseudo-label-receipt.json").read_text())
        assert receipt["rows"] == 4 and receipt["experimental_only"]
