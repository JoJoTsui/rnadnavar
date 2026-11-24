import importlib.util
from pathlib import Path

import numpy as np

path = Path(__file__).parents[1] / "bin" / "wes_alt_read_evidence.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_mismatches_use_only_valid_alt_flanks():
    reads = {
        "allele_support": np.array([2, 2, 2, 1]),
        "position_mask": np.array([[1, 1, 1], [0, 1, 1], [1, 0, 1], [1, 1, 1]]),
        "mapping_quality": np.array([60, 50, 1, 1]),
        "base_quality": np.array([[0, 30, 0], [0, 20, 0], [0, 1, 0], [0, 1, 0]]),
        "strand": np.array([0, 1, 0, 0]),
        "differs_ref": np.array([[1, 1, 0], [1, 1, 0], [1, 1, 1], [1, 1, 1]]),
        "insert_size": np.array([-100, 200, 4, 4]),
    }
    actual = module.alt_read_evidence(reads, 2, 1)
    assert actual == {"reads": 2, "median_mq": 55., "median_focal_bq": 25.,
                      "both_strands": True, "flank_mismatch_fraction": 1 / 3,
                      "median_abs_insert": 150.}
    assert module.alt_read_evidence(reads, 3, 1)["median_mq"] is None
    assert module.alt_read_evidence(reads, 3, 1)["reads"] == 0
