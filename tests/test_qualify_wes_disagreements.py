import importlib.util
from pathlib import Path
import sys

import pytest


bin_dir = Path(__file__).parents[1] / "bin"
spec = importlib.util.spec_from_file_location("qualify_disagreements", bin_dir / "qualify_wes_disagreements.py")
audit = importlib.util.module_from_spec(spec)
sys.path.insert(0, str(bin_dir))
try:
    spec.loader.exec_module(audit)
finally:
    sys.path.pop(0)


def row(donor, position):
    return {"sample_id": donor + "_sample", "donor_id": donor, "key": ["chr2", position, "A", "C"],
            "nomination": audit.REF, "native_pre_cap": [[22, 20, 2, 0], [20, 20, 0, 0]]}


def test_balanced_selection_ignores_scores_and_order():
    rows = [row(donor, pos) for donor in ("one", "two") for pos in range(1, 8)]
    result = audit.balanced_subset(rows, 4)
    reversed_and_changed = [{**r, "somatic_score": i} for i, r in enumerate(reversed(rows))]
    actual = audit.balanced_subset(reversed_and_changed, 4)
    assert [(r["donor_id"], r["key"]) for r in actual] == [(r["donor_id"], r["key"]) for r in result]
    assert [sum(r["donor_id"] == donor for r in result) for donor in ("one", "two")] == [4, 4]


@pytest.mark.parametrize(("nomination", "fragments", "older", "rna", "result"), [
    (audit.REF, (24, 2, 2, 0, 2), False, 0, "eligible"),
    (audit.REF, (24, 2, 2, 0, 2), True, 0, "older_dna_index"),
    (audit.REF, (24, 2, 2, 0, 2), False, 1, "rna_conflict"),
    (audit.REF, (24, 2, 2, 0, 1), False, 0, "incomplete_pairs"),
    (audit.REF, (24, 2, 2, 0, 0), False, 0, "incomplete_pairs"),
    (audit.GERMLINE, (24, 2, 2, 0, 2), False, 0, "germline_review_only"),
])
def test_weak_gate_requires_exact_discordance(nomination, fragments, older, rna, result):
    assert audit.weak_outcome({**row("one", 1), "nomination": nomination}, fragments, older, rna) == result
