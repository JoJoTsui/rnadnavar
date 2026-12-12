"""Verify v4.1 role, public truth and resource boundaries."""

import gzip
import importlib
from pathlib import Path

import pysam
import pytest


@pytest.fixture
def script(monkeypatch):
    monkeypatch.syspath_prepend(
        str(Path(__file__).parents[1] / "scripts/evosomatic_v41")
    )
    return importlib.import_module


def test_public_chromosome_and_supervision(script):
    stage = script("stage")
    receipt = {
        "schema": "contrast.parts.2",
        "sample": "HG008",
        "role": "public",
        "chromosomes": ["chr20"],
        "parts": [{"chrom": "chr20", "file": "chr20.npz", "n": 12}],
        "n": 12,
        "unsupported": None,
        "files": {"normal": "n", "tumor": "t"},
    }
    stage.verify_receipt("HG008", "benchmark", receipt)
    for error in [
        {"role": "train"},
        {"unsupported": {}},
        {"files": dict(receipt["files"], rna="r")},
        {"chromosomes": ["chr1"]},
        {"n": 11},
    ]:
        with pytest.raises(ValueError):
            stage.verify_receipt("HG008", "benchmark", receipt | error)


def test_fit_only_reads_development_receipts(tmp_path, script):
    stage = script("stage")
    train = [f"T{i}" for i in range(29)]
    plan = {
        "development_only": True,
        "arms": {"all": train, "4": train[:4], "12": train[:12]},
        "valid": [f"V{i}" for i in range(7)],
        "test": ["X", "Y"],
    }
    selection = stage.write(tmp_path / "selection.json", stage.encode(plan))
    records = {}
    for role, names in stage.members(plan).items():
        for name in names:
            path = f"features/{name}/receipt.json"
            h = "deliberately unavailable"
            if role in {"valid", "train"}:
                chroms = [f"chr{i}" for i in stage.CHROMS[role]]
                receipt = {
                    "schema": "contrast.parts.2",
                    "sample": name,
                    "role": role,
                    "chromosomes": chroms,
                    "parts": [{"chrom": c, "file": c + ".npz", "n": 1} for c in chroms],
                    "n": len(chroms),
                    "files": {"normal": "n", "tumor": "t", "rna": "r"},
                    "unsupported": {},
                    "native": "b",
                    "producer": "p",
                }
                (tmp_path / path).parent.mkdir(parents=True)
                h = stage.write(tmp_path / path, stage.encode(receipt))
            records[name] = {"role": role, "path": path, "sha256": h}
    m = {
        "schema": "rnadnavar.dataset_v4_1.1",
        "training_roles": ["train"],
        "hard_negative_input": None,
        "selection_sha256": selection,
        "records": records,
        "native": "b",
        "producer": "p",
    }
    h = stage.write(tmp_path / "dataset.json", stage.encode(m))
    _, batch, _ = stage.load_development(tmp_path, h)
    assert list(batch) == train + plan["valid"]
    records["X"]["role"] = "train"
    (tmp_path / "dataset.json").write_bytes(stage.encode(m))
    with pytest.raises(ValueError, match="role conflict"):
        stage.load_development(
            tmp_path, script("selection").digest(tmp_path / "dataset.json")
        )


def test_gate_uses_tightest_scheduler_limit(script):
    workers = script("gate").workers
    assert [workers(4, 12, 12), workers(29, 3, 8), workers(12, 8, 4)] == [4, 3, 3]
    with pytest.raises(ValueError):
        workers(4, 2, 1)


def test_protected_intervals_and_original_ref_span(script):
    truth = script("truth")
    targets = truth.merge([(20, 30), (10, 16), (16, 18), (25, 31)])
    assert targets == [(10, 18), (20, 31)]
    protected = [(0, 12), (14, 23), (26, 28), (31, 40)]
    score = truth.overlap(targets, protected, subtract=True)
    assert score == [(12, 14), (23, 26), (28, 31)]
    assert truth.overlap(targets, protected) == [(10, 12), (14, 18), (20, 23), (26, 28)]
    assert truth.inside(score, 12, "AC")
    assert not truth.inside(score, 13, "AC")
    assert not truth.inside(score, 14, "A")
    assert not truth.inside(score, 11, "A")
    assert not truth.inside([], 11, "A")


def test_vcf_position_ref_and_multiallelic_preserved(tmp_path, script):
    truth = script("truth")
    path = tmp_path / "truth.vcf.gz"
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr20\nTTACGT\n")
    pysam.faidx(str(fa))
    with gzip.open(path, "wt") as out:
        out.write("chr20\t3\t.\tAC\tA,T\t.\t.\t.\tGT\t1|2\n")
        out.write("chr20\t1\t.\tC\tA\t.\t.\t.\tGT\t1|.\n")
    with pysam.FastaFile(str(fa)) as ref:
        records = truth.variants(path, ref)
        assert next(records) == ("chr20", 2, "AC", "A,T", ".", ["1|2"])
        with pytest.raises(ValueError, match="REF mismatch"):
            next(records)


def test_tied_scores_use_end_of_tie_precision(script):
    import numpy as np

    ap = script("stability").ap
    scores = np.array([1.0, 1.0, 0.0])
    for labels in ([True, False, True], [False, True, True]):
        assert ap(scores, np.array(labels)) == pytest.approx((0.5 + 2 / 3) / 2)
    with pytest.raises(ValueError, match="no validation positives"):
        ap(scores, np.zeros(3, dtype=bool))


def test_manifest_reread_rejects_nulls_extra_and_missing(tmp_path, script, monkeypatch):
    release = script("release")
    payload = tmp_path / "meta.json"
    payload.write_bytes(b"{}\n")
    pin = release.digest(payload)
    monkeypatch.setattr(
        release, "verify_coverage", lambda root: {root / "meta.json": pin}
    )
    lines = release.inventory(tmp_path)
    assert lines == f"{pin}  meta.json\n".encode()
    (tmp_path / "SHA256SUMS").write_bytes(lines)
    assert release.inventory(tmp_path) == lines
    extra = tmp_path / "extra.md"
    extra.write_bytes(b"new file")
    assert release.inventory(tmp_path) != lines
    extra.write_bytes(bytes(158))
    with pytest.raises(ValueError, match="NUL metadata"):
        release.inventory(tmp_path)
    extra.unlink()
    payload.unlink()
    with pytest.raises(ValueError, match="missing authenticated files"):
        release.inventory(tmp_path)


def test_public_copy_resumption_rechecks_every_file(tmp_path, script):
    public = script("public")
    src = tmp_path / "source"
    dst = tmp_path / "copy"
    src.write_bytes(b"authentic")
    expected = public.digest(src)
    public.stage_source(src, dst, expected)
    public.stage_source(src, dst, expected)
    dst.write_bytes(bytes(9))
    with pytest.raises(ValueError, match="bad partial"):
        public.stage_source(src, dst, expected)
    assert dst.read_bytes() == bytes(9)


def test_zero_indels_are_sparse_and_nonzero_requires_accounting(script):
    from types import SimpleNamespace

    import numpy as np

    torch = pytest.importorskip("torch")
    part = {
        "sites": np.array([b"A"]),
        "label": np.array([2], dtype=np.int8),
        "normal": np.zeros((1, 4)),
        "tumor": np.zeros((1, 4)),
        "rna": np.zeros((1, 4)),
    }
    adapter = SimpleNamespace(
        parts=lambda _: [(None, part)],
        geometry=lambda _: np.array([[0]]),
        make_features=lambda *_: (torch.zeros((1, 1)), torch.ones((1, 1))),
    )
    batch = {"T": (None, {"n": 1, "unsupported": {"Somatic": 0}}, None)}
    summary = {
        "T": {
            "n": 1,
            "counts": {"Somatic": 1, "Reference": 0, "Germline": 0, "somatic_snv": 1},
        }
    }
    materialize = script("train").materialize
    assert materialize(batch, summary, adapter, "cpu")[2].tolist() == [2]
    adapter.geometry = lambda _: np.array([[6]])
    with pytest.raises(ValueError, match="class count"):
        materialize(batch, summary, adapter, "cpu")
