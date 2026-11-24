import importlib.util
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")

path = Path(__file__).parents[1] / "bin" / "wes_fragment_inputs.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_matched_inputs_share_availability_and_read_counts():
    rows = [None, [12, 2, 1, 1, 0], [10, 0, 0, 0, 0]]
    full = module.fragment_inputs(rows, use_exact=True)
    reads = module.fragment_inputs(rows, use_exact=False)
    assert full["fragment_available"].tolist() == [False, True, True]
    assert torch.equal(full["fragment_available"], reads["fragment_available"])
    assert torch.equal(full["fragment_counts"][:, :2], reads["fragment_counts"][:, :2])
    assert reads["fragment_counts"][:, 2:].count_nonzero() == 0
    assert full["fragment_counts"][0].count_nonzero() == 0
    assert full["fragment_counts"][1].tolist() == [12., 2., 1., 1., 0.]


@pytest.mark.parametrize("counts", [[1, 2], [-1, 0, 0, 0, 0], [True, 0, 0, 0, 0]])
def test_bad_fragment_sidecars_are_rejected(counts):
    with pytest.raises(ValueError):
        module.fragment_inputs([counts], use_exact=False)
