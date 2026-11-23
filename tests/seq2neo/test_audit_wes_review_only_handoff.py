from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_review_only_handoff import exact_review_join


def frames():
    rows = [
        {"sample_id": "s1", "donor": "d1", "key": ["chr2", 7, "A", "G"], "label_status": "unresolved"},
        {"sample_id": "s1", "donor": "d1", "key": ["chr2", 7, "A", "C"], "label_status": "unresolved"},
        {"sample_id": "s2", "donor": "d2", "key": ["chr2", 7, "A", "G"], "label_status": "unresolved"},
    ]
    return rows, [dict(row) for row in reversed(rows)], [
        {"sample": row["sample_id"], "key": row["key"]} for row in rows
    ]


def test_exact_join_keys_cover_sample_and_alt():
    queue, evidence, molecular = frames()
    result = exact_review_join(queue, evidence, molecular)
    assert [row for row, _, _ in result] == [queue[1], queue[0], queue[2]]
    assert all(row["key"] == other["key"] == geometry["key"] for row, other, geometry in result)
    assert all(row["sample_id"] == other["sample_id"] == geometry["sample"]
               for row, other, geometry in result)


@pytest.mark.parametrize("mutation", ["missing", "duplicate", "donor", "class"])
def test_evidence_must_match_unresolved_queue(mutation):
    queue, evidence, molecular = frames()
    if mutation == "missing":
        molecular.pop()
    elif mutation == "duplicate":
        evidence.append(evidence[0])
    elif mutation == "donor":
        evidence[0]["donor"] = "d3"
    else:
        evidence[0]["label_status"] = "Reference"
    with pytest.raises(ValueError):
        exact_review_join(queue, evidence, molecular)
