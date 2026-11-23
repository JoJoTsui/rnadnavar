import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest


SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/audit_wes_library_thinning.py"


def row(pos, **overrides):
    return {"key": ["chr1", pos, "A", "C"], "tumor_depth": 21, "tumor_alt": 2,
            "normal_depth": 20, "normal_alt": 0, **overrides}


def ledger(*ll_rows):
    return {"reference": "GRCh38", "panels": [
        {"panel": "LL", "rows": list(ll_rows)},
        {"panel": "IL", "rows": [row(1)]},
    ]}


def invoke(root, payload, *, sha=None):
    src = root / "ledger.json"
    data = json.dumps(payload).encode()
    src.write_bytes(data)
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--ledger", str(src),
         "--ledger-sha256", sha or hashlib.sha256(data).hexdigest(),
         "--outdir", str(root / "out")],
        capture_output=True, text=True, check=False,
    )


def test_exact_draw_and_normal_gates(tmp_path):
    payload = ledger(row(1), row(2, normal_depth=19), row(3, normal_alt=1),
                     row(4, tumor_depth=29, tumor_alt=1),
                     row(5, tumor_depth=29, tumor_alt=3))
    result = invoke(tmp_path, payload)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    assert report["training_authorized"] is False
    assert report["labels_admitted"] == 0
    assert report["shared_keys"] == 1
    panel = report["panels"]["LL"]
    assert panel["denominator"] == 5
    rows = panel["rows"]
    draw = rows[0]["draws"]["20"]
    # Uniformly omit one of 21 templates. Nineteen omissions keep both ALT.
    assert draw["numerator"] * 21 == draw["denominator"] * 19
    for i, depth, reason in [
        (0, "29", "tumor_depth_below_draw"),
        (1, "20", "normal_depth_below_20"),
        (2, "20", "normal_alt_observed"),
        (3, "20", "tumor_alt_below_two"),
        (4, "29", "tumor_nonalt_below_draw"),
    ]:
        assert rows[i]["draws"][depth] == {"numerator": 0, "denominator": 1, "reason": reason}
    assert panel["depths"]["20"]["positive_sites"] == 2
    assert panel["depths"]["29"]["expected_count"] == 0


def test_depth_29_keeps_both_alt_templates(tmp_path):
    result = invoke(tmp_path, ledger(row(1, tumor_depth=29)))
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    draw = report["panels"]["LL"]["rows"][0]["draws"]["29"]
    assert draw == {"numerator": 1, "denominator": 1, "reason": None}


def test_permutation_preserves_science_outputs(tmp_path):
    p = ledger(row(1), row(2, tumor_depth=29))
    assert invoke(tmp_path, p).returncode == 0
    first = json.loads((tmp_path / "out/report.json").read_text())
    next_dir = tmp_path / "next"
    next_dir.mkdir()
    p["panels"][0]["rows"].reverse()
    p["panels"].reverse()
    assert invoke(next_dir, p).returncode == 0
    second = json.loads((next_dir / "out/report.json").read_text())
    assert first["panels"] == second["panels"]


@pytest.mark.parametrize("rows", [
    (row(1), row(1)),
    (row(1, normal_alt=True),),
    (row(1, tumor_alt=22),),
    (row(1, key=["chrX", 1, "A", "C"]),),
    (row(1, extra=1),),
    (),
])
def test_invalid_ledgers_refused(tmp_path, rows):
    assert invoke(tmp_path, ledger(*rows)).returncode != 0
    assert not (tmp_path / "out").exists()


def test_hash_and_existing_report_refusal(tmp_path):
    p = ledger(row(1))
    assert invoke(tmp_path, p, sha="0" * 64).returncode != 0
    assert not (tmp_path / "out").exists()
    assert invoke(tmp_path, p).returncode == 0
    report = tmp_path / "out/report.json"
    before = report.read_bytes()
    assert invoke(tmp_path, ledger(row(2))).returncode != 0
    assert report.read_bytes() == before
