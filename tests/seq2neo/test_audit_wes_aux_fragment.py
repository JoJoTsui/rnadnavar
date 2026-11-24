from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_aux_fragment import fragment_target


def obs(base, mate):
    return base, mate, False, False, False


@pytest.mark.parametrize(("case", "expected"), [
    ({"a": [obs("T", 64), obs("T", 128)]}, 1),
    ({"a": [obs("T", 64)], "b": [obs("T", 64)]}, 0),
    ({"a": [obs("T", 64), obs("T", 64)]}, None),
    ({"a": [obs("T", 64), obs("T", 128), obs("A", 64)]}, None),
    ({"a": [obs("T", 64), obs("A", 128)], "b": [obs("T", 64)]}, None),
    ({"a": [obs("T", 64)]}, None),
    ({"a": [obs("T", 64), obs("T", 128)], "b": [obs("T", 64)]}, None),
])
def test_technical_target_ignores_unrelated_reference_templates(case, expected):
    assert fragment_target({**case, "REF": [obs("A", 64)]}, "T") == expected
