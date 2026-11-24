import importlib.util
from pathlib import Path

import pytest


path = Path(__file__).parents[1] / "bin" / "wes_shallow_support.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


@pytest.mark.parametrize(("args", "cell"), [
    ((1, 0, 19, 2), ("1-9", "0", "1-19", "2-3")),
    ((9, 1, 20, 3), ("1-9", "1", "20-39", "2-3")),
    ((10, 1, 39, 4), ("10-19", "1", "20-39", "4+")),
    ((19, 2, 40, 5), ("10-19", "2+", "40+", "4+")),
])
def test_support_cell_boundaries(args, cell):
    assert module.support_cell(*args) == cell


@pytest.mark.parametrize("args", [(0, 0, 20, 2), (20, 1, 25, 5), (4, 5, 40, 2),
                                  (10, 0, 30, 1), (10, 0, 2, 3), (True, 0, 20, 2)])
def test_invalid_counts_are_rejected(args):
    with pytest.raises(ValueError):
        module.support_cell(*args)
