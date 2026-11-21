"""Exercise deterministic normal template selection and the feature-boundary invariant."""

import importlib
from dataclasses import dataclass
from pathlib import Path

import pytest


@pytest.fixture
def intervention(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
    return importlib.import_module("prepare_wes_alt2_normal_depth")


@dataclass(frozen=True)
class Read:
    query_name: str
    ordinal: int


def test_sparse_caps_share_whole_templates_and_original_alignment_order(intervention):
    reads = [Read(f"query-{i % 24}", i) for i in range(47)]
    levels = intervention.sparse_templates(reads, 17, "frozen-site", caps=(8, 20))
    small, large = levels[8], levels[20]

    assert len({record.query_name for record in small}) == 8
    assert len({record.query_name for record in large}) == 20
    assert set(small) < set(large) < set(reads)
    for observed in (small, large):
        names = {record.query_name for record in observed}
        assert observed == [record for record in reads if record.query_name in names]
    assert intervention.sparse_templates(reads, 17, "frozen-site", caps=(8, 20)) == levels
    assert intervention.sparse_templates(reads, 41, "frozen-site", caps=(8, 20))[8] != small


def test_missing_template_name_cannot_be_downsampled_as_one_read(intervention):
    with pytest.raises(ValueError, match="query name"):
        intervention.sparse_templates([Read("*", 0)], 17, "frozen-site", caps=(8, 20))


def test_normal_only_arm_can_change_read_lengths_but_cannot_change_tumor(intervention):
    np = pytest.importorskip("numpy")
    original = {
        "precap": np.array([[7, 2], [2, 0], [0, 0]]),
        "presence": np.array([True, True, False]),
        "reference_valid": np.array([True, False, True]),
        "tumor_dna.base_quality": np.array([20, 30]),
        "normal_dna.base_quality": np.array([40]),
    }
    alternate = {**original, "precap": np.array([[7, 2], [50, 12], [0, 0]]),
                 "normal_dna.base_quality": np.array([25, 30, 25])}
    intervention.verify_arrays(original, alternate, normal_only=True)
    with pytest.raises(ValueError, match="precap"):
        intervention.verify_arrays(original, alternate, normal_only=False)
    for mutated in (
        {**alternate, "precap": np.array([[7, 3], [50, 12], [0, 0]])},
        {**alternate, "reference_valid": np.array([False, False, True])},
        {**alternate, "tumor_dna.base_quality": np.array([24, 30])},
    ):
        with pytest.raises(ValueError, match="array"):
            intervention.verify_arrays(original, mutated, normal_only=True)
