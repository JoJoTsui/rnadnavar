import hashlib
import json

import build_v4_hard_negatives as hn
import pysam
import pytest

SAMPLE = "PRJNA298376_4060"
SITE = ("chr19", 10, "C", "T")


def test_groups_enforce_both_splits_and_reservations():
    donor, alias = "PRJNA298330_3948", "PRJNA298376_3948"
    roles = {donor: "train", alias: "test"}
    pools = dict.fromkeys(roles, "train_pool")
    sealed = set()
    args = ({donor}, {alias: donor}, roles, pools, sealed)
    with pytest.raises(ValueError):
        hn.training_group(donor, "chr19", *args)
    roles[alias] = "train"
    assert hn.training_group(donor, "chr19", *args) == sorted(roles)
    with pytest.raises(ValueError):
        hn.training_group(alias, "chr19", *args)
    pools[alias] = "reserved"
    with pytest.raises(ValueError):
        hn.training_group(donor, "chr19", *args)
    pools[alias] = "train_pool"
    sealed.add(alias)
    with pytest.raises(ValueError):
        hn.training_group(donor, "chr19", *args)


@pytest.mark.parametrize("chrom", ["chr1", "chr21", "chr22", "1", "chrUn"])
def test_exclude_nontraining_and_unknown_contigs(chrom):
    with pytest.raises(ValueError):
        hn.training_group(SAMPLE, chrom, {SAMPLE}, {}, {SAMPLE: "train"}, {SAMPLE: "train_pool"}, set())


def test_delta_must_match_f2_without_touching_primary_labels():
    other = (*SITE[:3], "A")
    before = {SITE: "Reference", other: "Reference"}
    after = {other: "Reference"}
    qc = {SITE: {"alt_fragments": 2}, other: {"alt_fragments": 1}}
    assert hn.removals(before, after, {}, after, qc) == [SITE]
    with pytest.raises(ValueError):
        hn.removals(before, after, {SITE: "Somatic"}, {**after, SITE: "Somatic"}, qc)
    with pytest.raises(ValueError):
        hn.removals(before, after, {}, after, {other: qc[other]})
    with pytest.raises(ValueError):
        hn.removals(before, before, {}, before, qc)


def test_template_recount_distinguishes_mates_conflicts_and_duplicates():
    def read(name, base, flag, bq=35, mq=50):
        r = pysam.AlignedSegment()
        r.query_name = name
        r.query_sequence = base
        r.query_qualities = [bq]
        r.reference_start = 9
        r.cigarstring = "1M"
        r.mapping_quality = mq
        r.flag = flag
        r.set_tag("RG", "lib")
        return r

    reads = [
        read("a", "T", 99),
        read("a", "T", 147),
        read("b", "T", 99),
        read("c", "T", 99),
        read("c", "C", 147),
        read("dup", "T", 99 | 1024),
        read("low", "T", 99, bq=10),
        read("bad", "T", 99, mq=10),
    ]
    assert hn.templates(reads, SITE) == {
        "ref": 0,
        "alt": 2,
        "other": 1,
        "depth": 3,
        "alt_before_quality": 5,
        "alt_after_mq": 4,
    }


def counts(n, alt=0):
    return {"depth": n, "ref": n - alt, "alt": alt, "other": 0}


def test_withhold_ambiguous_or_underpowered_artifact_reviews():
    review = {
        "decision": "confirmed_artifact",
        "context_review": "clear",
        "normal": counts(299),
        "tumor": counts(299),
    }
    normal, tumor = counts(25), counts(25, 2)
    assert hn.decision(SITE, normal, tumor, None) == "no_independent_review"
    assert hn.decision(SITE, normal, tumor, review) == "supported"
    for change in (
        {"tumor": counts(298)},
        {"context_review": "uncertain"},
        {"decision": "ambiguous"},
        {"normal": counts(300, 1)},
    ):
        assert hn.decision(SITE, normal, tumor, review | change) != "supported"
    assert hn.decision(SITE, counts(0), tumor, review) != "supported"
    assert hn.decision(SITE, counts(25, 1), tumor, review) != "supported"
    assert hn.decision(SITE, normal, counts(25, 1), review) != "supported"


def test_germline_requires_concordant_discovery_and_independent_assay():
    normal, tumor = counts(20, 5), counts(20, 3)
    report = {"decision": "confirmed_germline", "context_review": "clear", "normal": normal, "tumor": tumor}
    assert hn.decision(SITE, normal, tumor, report) == "supported"
    assert hn.decision(SITE, counts(60), tumor, report) == "discordant_germline"
    assert hn.decision(SITE, normal, tumor, report | {"normal": counts(60)}) != "supported"


@pytest.fixture
def independent_inputs(tmp_path):
    path = tmp_path / "paired.json"
    meta = {"sample_id": SAMPLE, "purpose": "training_only", "build": "GRCh38", "used_for_evaluation": False}
    assay = meta | {
        "vcf_sha256": "a" * 64,
        "thresholds": {
            "MAPQ": 20,
            "BQ": 20,
            "BAQ": True,
            "flag_filter": 0xF04,
            "ignore_overlaps": True,
            "ignore_orphans": True,
        },
        "results": [{"site": SITE, "normal": counts(300), "tumor": counts(300)}],
    }
    path.write_text(json.dumps(assay))
    review = {"site": SITE, "decision": "confirmed_artifact", "context_review": "clear"}
    report = meta | {
        "schema": "v4-independent-review-v1",
        "independent_paired_dna": True,
        "assay_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "results": [review],
    }
    return path, assay, report


def test_bind_assay_and_adjudication_to_training_only_alleles(independent_inputs):
    path, assay, report = independent_inputs
    review = report["results"][0]
    approved = hn.reviews(report, path, SAMPLE, "a" * 64, {SITE})[SITE]
    assert hn.decision(SITE, counts(25), counts(25, 2), approved) == "supported"
    for change in (
        {"used_for_evaluation": True},
        {"purpose": "test"},
        {"sample_id": "alias"},
        {"independent_paired_dna": False},
        {"assay_sha256": "b" * 64},
        {"results": [review, review]},
    ):
        with pytest.raises(ValueError):
            hn.reviews(report | change, path, SAMPLE, "a" * 64, {SITE})
    with pytest.raises(ValueError):
        hn.reviews(report, path, SAMPLE, "a" * 64, set())
    with pytest.raises(ValueError):
        hn.reviews(report, path, SAMPLE, "c" * 64, {SITE})
    path.write_text(json.dumps(assay | {"used_for_evaluation": True}))
    report["assay_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError):
        hn.reviews(report, path, SAMPLE, "a" * 64, {SITE})


def test_assay_class_must_match_original_filter(independent_inputs):
    path, assay, report = independent_inputs
    assay["results"][0]["class"] = "Somatic"
    path.write_text(json.dumps(assay))
    report["assay_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="class"):
        hn.reviews(report, path, SAMPLE, "a" * 64, {SITE})


@pytest.mark.parametrize("context", ["uncertain", None, "clear"])
def test_review_cannot_override_unresolved_assay_context(independent_inputs, context):
    path, assay, report = independent_inputs
    assay["results"][0].update({"class": "Reference", "context_review": context})
    path.write_text(json.dumps(assay))
    report["assay_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    reviewed = hn.reviews(report, path, SAMPLE, "a" * 64, {SITE})[SITE]
    reason = hn.decision(SITE, counts(25), counts(25, 2), reviewed)
    assert reason == ("supported" if context == "clear" else "unresolved_biological_context")
    assert reviewed["assay_context_review"] == context


def test_review_only_and_binary_outputs_are_separate(tmp_path):
    withheld = {"site": SITE, "reason": "no_independent_review", "original_filter": "Reference"}
    hn.publish(tmp_path / "audit", {}, [withheld])
    manifest = json.loads((tmp_path / "audit/manifest.json").read_text())
    assert manifest["training_input"] is None
    assert not (tmp_path / "audit/hard_negatives.jsonl").exists()
    approved = {"site": ["chr19", 20, "A", "G"], "reason": "supported", "original_filter": "Reference"}
    out = tmp_path / "reviewed"
    hn.publish(out, {}, [withheld, approved])
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["outputs"]["audit.jsonl"]["rows"] == 2
    path = out / manifest["training_input"]
    assert json.loads(path.read_text()) == approved | {"binary_somatic_target": 0}
    for line in (out / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        assert digest == hashlib.sha256((out / name).read_bytes()).hexdigest()
    with pytest.raises(FileExistsError):
        hn.publish(out, {}, [])


def test_readback_rejects_same_length_nul_bytes(tmp_path, monkeypatch):
    path = tmp_path / "audit.jsonl"
    monkeypatch.setattr(type(path), "read_bytes", lambda self: bytes(self.stat().st_size))
    with pytest.raises(OSError, match="Failed readback"):
        hn.write_verified(path, b'{"count": 1}\n')
