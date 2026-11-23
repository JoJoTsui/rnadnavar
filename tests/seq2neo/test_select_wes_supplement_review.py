"""Exercise the bounded supplement review selection CLI at its command boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/select_wes_supplement_review.py")


def candidate(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G"), source_depth=30,
              archive_state="exact", omission_reason="omitted from the source ALT two pool"):
    return {"sample_id": sample_id, "donor": donor, "key": list(key),
            "source_depth": source_depth, "archive_state": archive_state,
            "omission_reason": omission_reason}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_ledger(path, candidates, *, reference="GRCh38", reserved=("R9",)):
    payload = {"reference": reference, "reserved_donors": list(reserved),
               "candidates": list(candidates)}
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def invoke(tmp_path, ledger, *, outdir=None, sha=None):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--ledger", str(ledger), "--ledger-sha256", sha or digest(ledger),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def load_report(tmp_path):
    return json.loads((tmp_path / "out/report.json").read_text())


def failure(tmp_path, ledger, **kwargs):
    result = invoke(tmp_path, ledger, **kwargs)
    assert result.returncode == 2, result.stdout
    assert not (tmp_path / "out").exists()
    return result.stderr


@pytest.fixture
def ledger(tmp_path):
    return write_ledger(
        tmp_path / "ledger.json",
        [candidate(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G")),
         candidate(sample_id="S2", donor="D2", key=("chr3", 200, "C", "T"),
                   source_depth=25, archive_state="absent")])


def test_report_publishes_scope_binding_and_counts(tmp_path, ledger):
    result = invoke(tmp_path, ledger)
    assert result.returncode == 0, result.stderr
    report = load_report(tmp_path)

    assert report["schema"] == "wes_supplement_review_selection.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["ledger"]["sha256"] == digest(ledger)
    assert len(report["implementation"]["script_sha256"]) == 64
    assert len(report["implementation"]["shared_helper_sha256"]) == 64
    assert report["label_admitted"] is False
    assert report["training_authorized"] is False
    assert report["counts"]["eligible_candidates"] == 2
    assert report["counts"]["rows_selected"] == 2
    assert report["counts"]["distinct_donors"] == 2
    assert report["counts"]["archive_states"] == {"exact": 1, "absent": 1, "unscanned": 0}


def test_selection_is_reproducible_and_ranked_by_frozen_digest(tmp_path, ledger):
    assert invoke(tmp_path, ledger).returncode == 0
    first = load_report(tmp_path)

    second_ledger = write_ledger(tmp_path / "ledger2.json",
                                  json.loads(ledger.read_text())["candidates"])
    assert invoke(tmp_path, second_ledger, outdir=tmp_path / "out2").returncode == 0
    second = json.loads((tmp_path / "out2/report.json").read_text())

    assert first["selected"] == second["selected"]
    for row in first["selected"]:
        payload = json.dumps(["v35-supplement-review-v1", row["sample_id"], row["donor"],
                              list(row["key"])], separators=(",", ":"))
        assert row["rank_digest"] == hashlib.sha256(payload.encode("utf-8")).hexdigest()
    assert first["selected"] == sorted(first["selected"],
                                        key=lambda item: (item["donor"], item["band"],
                                                          item["rank"]))


def test_two_per_band_and_separate_bands(tmp_path):
    rows = []
    for index in range(4):
        rows.append(candidate(sample_id="S1", donor="D1",
                              key=("chr2", 100 + index, "A", "G"), source_depth=30))
    for index in range(3):
        rows.append(candidate(sample_id="S1", donor="D1",
                              key=("chr3", 200 + index, "C", "T"), source_depth=25))
    ledger = write_ledger(tmp_path / "ledger.json", rows)
    assert invoke(tmp_path, ledger).returncode == 0
    report = load_report(tmp_path)

    bands = report["counts"]["per_donor"]["D1"]["bands"]
    assert bands["20-29"]["eligible"] == 3
    assert bands["20-29"]["selected"] == 2
    assert bands["20-29"]["eligible_not_selected"] == 1
    assert bands["30-39"]["eligible"] == 4
    assert bands["30-39"]["selected"] == 2
    assert bands["30-39"]["eligible_not_selected"] == 2
    assert report["counts"]["rows_selected"] == 4
    assert len({row["key"][1] for row in report["selected"]
                if row["band"] == "20-29"}) == 2


def test_empty_band_is_reported(tmp_path, ledger):
    assert invoke(tmp_path, ledger).returncode == 0
    report = load_report(tmp_path)
    bands = report["counts"]["per_donor"]["D1"]["bands"]
    assert bands["20-29"]["eligible"] == 0
    assert bands["20-29"]["selected"] == 0
    assert bands["20-29"]["empty"] is True
    assert bands["30-39"]["empty"] is False


def test_bound_hash_mismatch_is_rejected(tmp_path, ledger):
    stderr = failure(tmp_path, ledger, sha="0" * 64)
    assert "checksum mismatch" in stderr


def test_malformed_ledger_is_rejected(tmp_path):
    ledger = tmp_path / "ledger.json"
    ledger.write_text("{not json", encoding="utf-8")
    assert "failed" in failure(tmp_path, ledger)


def test_reserved_donor_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [candidate(sample_id="S1", donor="R9")])
    assert "reserved donor" in failure(tmp_path, ledger)


def test_alias_mapped_to_multiple_donors_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [candidate(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G")),
                           candidate(sample_id="S1", donor="D2", key=("chr3", 200, "C", "T"))])
    assert "multiple donors" in failure(tmp_path, ledger)


def test_multiple_aliquots_of_one_donor_are_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [candidate(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G")),
                           candidate(sample_id="S2", donor="D1", key=("chr3", 200, "C", "T"))])
    assert "multiple aliquots" in failure(tmp_path, ledger)


def test_duplicate_sample_allele_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [candidate(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G")),
                           candidate(sample_id="S1", donor="D1", key=("chr2", 100, "A", "G"),
                                     source_depth=25)])
    assert "duplicate sample-allele" in failure(tmp_path, ledger)


@pytest.mark.parametrize("depth", [19, 40, 30.0, "30", True])
def test_invalid_depth_is_rejected(tmp_path, depth):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [candidate(source_depth=depth)])
    assert "source_depth" in failure(tmp_path, ledger)


def test_invalid_allele_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json",
                          [candidate(key=("chr1", 100, "A", "G"))])
    assert "primary train chromosome" in failure(tmp_path, ledger)


def test_unsupported_candidate_field_is_rejected(tmp_path):
    row = candidate()
    row["evosomatic_hardness"] = 0.9
    ledger = write_ledger(tmp_path / "ledger.json", [row])
    assert "unsupported candidate field" in failure(tmp_path, ledger)


def test_unsupported_ledger_field_is_rejected(tmp_path):
    ledger = tmp_path / "ledger.json"
    ledger.write_text(json.dumps({"reference": "GRCh38", "reserved_donors": ["R9"],
                                   "candidates": [candidate()], "scores": {}}) + "\n",
                      encoding="utf-8")
    assert "unsupported ledger field" in failure(tmp_path, ledger)


def test_empty_candidate_list_is_rejected(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [])
    assert "nonempty candidates list" in failure(tmp_path, ledger)


def test_existing_output_directory_is_refused(tmp_path, ledger):
    (tmp_path / "out").mkdir()
    result = invoke(tmp_path, ledger)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr


def test_rejects_padded_reserved_donor(tmp_path):
    ledger = write_ledger(tmp_path / "ledger.json", [candidate(donor="R9 ")])
    assert "donor" in failure(tmp_path, ledger)


def test_rank_is_input_order_invariant_under_quota(tmp_path):
    candidates = [candidate(key=("chr2", n, "A", "T"), source_depth=22) for n in range(1, 8)]
    l1 = write_ledger(tmp_path / "ledger.json", candidates)
    l2 = write_ledger(tmp_path / "reversed.json", reversed(candidates))
    assert invoke(tmp_path, l1).returncode == 0
    assert invoke(tmp_path, l2, outdir=tmp_path / "reverse").returncode == 0
    report = load_report(tmp_path)
    reversed_report = json.loads((tmp_path / "reverse/report.json").read_text())
    expected = sorted(
        (hashlib.sha256(json.dumps(
            ["v35-supplement-review-v1", row["sample_id"], row["donor"], row["key"]],
            separators=(",", ":"),
        ).encode()).hexdigest(), list(row["key"]))
        for row in candidates
    )[:2]
    assert [(r["rank_digest"], r["key"]) for r in report["selected"]] == expected
    assert report["selected"] == reversed_report["selected"]
