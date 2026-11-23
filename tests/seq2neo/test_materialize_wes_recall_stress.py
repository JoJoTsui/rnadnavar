import sys
from pathlib import Path

import pytest

pytest.importorskip("pysam")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from materialize_wes_recall_stress import choose, materialize


KEY = ("chr1", 1234, "A", "C")


def test_conditioned_draw_is_order_independent():
    frame = {("RG", str(i)): i < 10 for i in range(65)}
    frame[("alternate", "7")] = True
    chosen = choose(frame, "LL", KEY, "conditioned")
    assert len(chosen) == 24
    assert sum(frame[k] for k in chosen) == 2
    assert chosen == choose(dict(reversed(list(frame.items()))), "LL", KEY, "conditioned")


def test_random_draw_is_blind_to_alt_annotation():
    frame = {("RG", str(i)): i < 10 for i in range(65)}
    first = choose(frame, "IL", KEY, "random")
    assert len(first) == 24
    assert first == choose({k: not v for k, v in frame.items()}, "IL", KEY, "random")


@pytest.mark.parametrize(("size", "alts"), [(23, 2), (24, 1), (24, 3)])
def test_impossible_conditioned_draw_refused(size, alts):
    with pytest.raises(ValueError, match="insufficient"):
        choose({("RG", str(i)): i < alts for i in range(size)}, "LL", KEY, "conditioned")

def test_rejects_existing_output_before_opening_inputs(tmp_path):
    baseline = tmp_path / "baseline.bam"
    baseline.write_bytes(b"read-only input")
    with pytest.raises(ValueError, match="distinct and fresh"):
        materialize("LL", [KEY], baseline, tmp_path / "baseline.bam.bai",
                    {"random": baseline, "conditioned": tmp_path / "other.bam"})
    assert baseline.read_bytes() == b"read-only input"
    assert not (tmp_path / "other.bam").exists()


def test_rejects_arm_paths_resolving_to_same_destination(tmp_path):
    path = tmp_path / "shared.bam"
    with pytest.raises(ValueError, match="distinct and fresh"):
        materialize("LL", [KEY], tmp_path / "baseline", tmp_path / "index",
                    {"random": path, "conditioned": tmp_path / "nested" / ".." / path.name})
    assert not path.exists()


def test_depth_and_seed_overrides_preserve_alt_conditioning():
    annotations = {("RG", str(i)): i < 5 for i in range(50)}
    key = ("chr2", 42, "A", "G")
    expected = choose(annotations, "test-panel", key, "conditioned")
    assert expected == choose(annotations, "test-panel", key, "conditioned", depth=24,
                              seed="v35-recall-stress-v1")
    chosen = choose(annotations, "test-panel", key, "conditioned", depth=32,
                    seed="v35-cohort-thinning-v1")
    assert len(chosen) == 32
    assert sum(annotations[identity] for identity in chosen) == 2
    assert chosen == choose(dict(reversed(tuple(annotations.items()))), "test-panel", key,
                            "conditioned", depth=32, seed="v35-cohort-thinning-v1")
