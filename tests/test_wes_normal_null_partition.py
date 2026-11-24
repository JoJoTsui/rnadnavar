import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pytest


path = Path(__file__).parents[1] / "bin" / "wes_normal_null_partition.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def read(name, coordinate, group="rg"):
    return SimpleNamespace(
        query_name=name, coordinate=coordinate, has_tag=lambda _: bool(group), get_tag=lambda _: group,
    )


def test_partition_preserves_all_records_and_keeps_mates_together():
    reads = [read(f"fragment-{i}", pos, group)
             for i in range(16) for pos in (30, 90, 400) for group in ("rg1", "rg2")]
    source = SimpleNamespace(references=("chr1",), fetch=lambda _, start, end: iter(
        [r for r in reads if start <= r.coordinate < end]
    ))
    parts = [module.AlignmentPartition(source, arm, 109531) for arm in (0, 1)]
    left, right = [list(part.fetch("chr1", 0, 500)) for part in parts]
    assert len(left) + len(right) == len(reads)
    assert {id(r) for r in left}.isdisjoint({id(r) for r in right})
    assert {module.fragment_identity(r) for r in left}.isdisjoint(
        {module.fragment_identity(r) for r in right}
    )
    assert set(r.coordinate for r in left) == {30, 90, 400}
    assert [part.references for part in parts] == [("chr1",), ("chr1",)]
    assert [id(r) for r in parts[0].fetch("chr1", 25, 45)] == [
        id(r) for r in left if r.coordinate == 30
    ]


@pytest.mark.parametrize("name", [None, "", "*"])
def test_missing_read_identity_cannot_silently_enter_a_partition(name):
    with pytest.raises(ValueError):
        module.fragment_arm(read(name, 20), 109531)


def test_invalid_partition_is_rejected():
    with pytest.raises(ValueError):
        module.AlignmentPartition(None, 2, 109531)
