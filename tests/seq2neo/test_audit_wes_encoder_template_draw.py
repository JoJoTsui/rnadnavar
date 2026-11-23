from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_encoder_template_draw import select_encoder_templates


def test_retains_model_alt_pair_and_excludes_other_native_alt():
    keep = {("rg", "one"), ("rg", "two")}
    other_alt = ("rg", "native-only")
    native = {key: True for key in keep | {other_alt}}
    native.update({("rg", str(i)): False for i in range(40)})
    model = dict.fromkeys(keep, 1)
    key = ("chr4", 100, "C", "T")
    group = select_encoder_templates(native, model, "test", key, depth=32, seed="fixed")
    assert len(group) == 32
    assert keep <= group and other_alt not in group
    assert group == select_encoder_templates(dict(reversed(tuple(native.items()))), model,
                                              "test", key, depth=32, seed="fixed")


def test_rejects_ambiguous_or_insufficient_model_alt_opportunity():
    first, second, filler = [("rg", v) for v in ("1", "2", "3")]
    native = {first: True, second: False, filler: False}
    args = ("test", ("chr4", 100, "C", "T"))
    assert select_encoder_templates(native, {first: 2}, *args, depth=2, seed="fixed") is None
    assert select_encoder_templates(native, {first: 1, second: 1}, *args, depth=2, seed="fixed") is None
    native[second] = True
    assert select_encoder_templates(native, {first: 1, second: 1}, *args, depth=4, seed="fixed") is None
    with pytest.raises(ValueError, match="depth"):
        select_encoder_templates(native, {first: 1, second: 1}, *args, depth=1, seed="fixed")
