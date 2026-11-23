import sys
from pathlib import Path

import pytest

pytest.importorskip("pysam")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from materialize_wes_recall_stress import choose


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
