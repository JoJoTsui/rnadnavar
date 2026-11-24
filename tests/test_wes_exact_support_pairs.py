import importlib.util
from pathlib import Path

import pytest


path = Path(__file__).parents[1] / "bin" / "wes_exact_support_pairs.py"
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def row(i, code, donor="a", depth=11):
    return {"sample_id": donor, "key": ("chr3", i, "A", "G"), "donor_id": donor,
            "class_code": code, "precap": [[10, 8, 2, 0], [depth, depth - 1, 1, 0]]}


def test_pairs_require_donor_and_exact_depth_and_ignore_score():
    rows = [row(1, 1), row(2, 2), row(3, 1), row(4, 2, donor="b"), row(5, 2, depth=12)]
    pairs, unused = module.exact_support_pairs(rows, 53)
    assert (pairs, unused) == module.exact_support_pairs(reversed(rows), 53)
    assert len(pairs) == 1 and pairs[0][1]["key"][1] == 2
    assert len(unused) == 3 and len({r["key"] for r in unused}) == 3


def test_duplicate_sample_allele_and_unsupported_class_are_rejected():
    with pytest.raises(ValueError):
        module.exact_support_pairs([row(1, 1), row(1, 2)], 1)
    with pytest.raises(ValueError):
        module.exact_support_pairs([row(1, 0)], 1)
