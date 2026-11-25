import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/freeze_wes_label_audit.py"


def case(pos, group="group-a", lane="candidate"):
    return dict(group=group, allele=["chr3", pos, "A", "G"], kind="SNV", lane=lane,
                stratum="case", evidence={"tumor_dna": {"ref": 14, "alt": 1, "other": 0, "ambiguous": 0},
                                          "normal_dna": None},
                metadata={"prediction": "Somatic", "review": lane})


def run(tmp_path, name, rows):
    source = tmp_path / f"{name}.jsonl"
    source.write_text("".join(json.dumps(row) + "\n" for row in rows))
    return subprocess.run([sys.executable, str(SCRIPT), str(source), str(tmp_path / name),
                           "--seed", "example-test-seed", "--per-stratum", "1"],
                          capture_output=True, text=True)


def records(root, file):
    return [json.loads(line) for line in (root / file).read_text().splitlines()]


def test_blinded_draw_is_order_independent_and_preserves_lanes(tmp_path):
    rows = [case(1), case(2), case(1, group="group-b"),
            case(3, lane="weak"), case(4, lane="admitted"),
            case(5, lane="protected"), case(6, lane="protected")]
    assert run(tmp_path, "a", rows).returncode == 0
    assert run(tmp_path, "b", reversed(rows)).returncode == 0
    root = tmp_path / "a"
    receipt = json.loads((root / "restricted-receipt.json").read_text())
    assert receipt["population"] == 7
    assert receipt["selected"] == 6
    assert receipt["seed"] == "example-test-seed"
    for name, checksum in receipt["outputs"].items():
        assert (root / name).read_bytes() == (tmp_path / "b" / name).read_bytes()
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == checksum
    reviewer = records(root, "reviewer.jsonl")
    restricted = records(root, "restricted.jsonl")
    assert all(r.keys() == {"blind_id", "kind", "evidence"} for r in reviewer)
    assert all(r["evidence"]["normal_dna"] is None for r in reviewer)
    assert {r["blind_id"] for r in reviewer} == {r["blind_id"] for r in restricted}
    assert sorted(r["lane"] for r in restricted) == [
        "admitted", "candidate", "candidate", "protected", "protected", "weak",
    ]
    assert run(tmp_path, "a", rows).returncode != 0


@pytest.mark.parametrize("rows,message", [
    ([], "empty input"),
    ([case(1), case(1, lane="protected")], "duplicate group and allele"),
    ([dict(case(1), evidence={"caller_status": None})], "invalid evidence roles"),
    ([dict(case(1), evidence={"tumor_dna": {"ref": True, "alt": 0, "other": 0, "ambiguous": 0}})],
     "invalid evidence counts"),
    ([dict(case(1), kind="insertion")], "allele and variant kind disagree"),
    ([dict(case(1), allele=["chr3", 1, "AAC", "GT"], kind="deletion")],
     "allele and variant kind disagree"),
    ([case(1), dict(case(2), metadata={"x": float("nan")})], "invalid JSON constant"),
])
def test_rejects_malformed_or_conflicting_input_without_publishing(tmp_path, rows, message):
    result = run(tmp_path, "invalid", rows)
    assert result.returncode != 0
    assert message in result.stderr
    assert not (tmp_path / "invalid").exists()
