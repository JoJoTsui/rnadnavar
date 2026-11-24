from copy import deepcopy
from hashlib import sha256
import importlib.util
from pathlib import Path

import pytest


script = Path(__file__).parents[1] / "bin" / "audit_paired_wes_retention.py"
spec = importlib.util.spec_from_file_location(script.stem, script)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def make_rows():
    rows = []
    for panel in audit.PANELS:
        for index, group in enumerate(("protected", "fp_proxy"), 1):
            rows.append({
                "panel": panel, "key": ["chr1", index, "A", "C"], "group": group,
                "expected": "Somatic", "donor": "SEQC2-HCC1395", "training_target": None,
                "unchanged": {"class": "Somatic", "stage": "scored", "logits": [0, -2, index]},
                "fragment": {"class": "Reference", "stage": "scored", "logits": [0, -2, -index]},
                "replay_logits": [0, -2, index],
            })
    return rows


def test_retain_proxy_ties_at_highest_valid_cutoff():
    assert audit.full_retention([2., 2., 4.], [1., 2., 3.]) == (2., 2, 1, 2)
    with pytest.raises(ValueError, match="no protected"):
        audit.full_retention([], [0.])
    with pytest.raises(ValueError, match="finite"):
        audit.full_retention([0.], [float("nan")])


def test_exact_key_reconciliation_and_loss_accounting():
    rows = make_rows()
    report = audit.evaluate(rows, reversed(rows))
    for panel in audit.PANELS:
        arms = report[panel]["arms"]
        assert arms["unchanged"]["in_sample_full_retention_proxies_retained"] == 1
        assert arms["mate_removal"]["in_sample_full_retention_proxies_retained"] == 0
        assert arms["mate_removal"]["argmax_protected_losses"] == 1
        assert arms["neutral"]["full_retention_delta_vs_unchanged"] == 0


@pytest.mark.parametrize(("update", "message"), [
    ({"key": ["chr1", 101, "A", "C"]}, "universes differ"),
    ({"key": ["chr1", 2, "A", "C"]}, "duplicate"),
    ({"fragment": {"class": "Somatic"}}, "disagrees"),
    ({"replay_logits": [0, -2, 10]}, "logit differs"),
    ({"training_target": "Reference"}, "nonempty target"),
])
def test_inconsistent_inputs_fail(update, message):
    rows = make_rows()
    edited = deepcopy(rows)
    edited[0].update(update)
    with pytest.raises(ValueError, match=message):
        audit.evaluate(edited, rows)


def test_archive_digest_binds_exact_bytes(tmp_path):
    path = tmp_path / "manifest.json"
    path.write_bytes(b"{}")
    assert audit._read_pinned(path, sha256(b"{}").hexdigest()) == {}
    path.write_bytes(b"{}\n")
    with pytest.raises(ValueError, match="checksum mismatch"):
        audit._read_pinned(path, sha256(b"{}").hexdigest())


def test_cli_rejects_archive_as_output(monkeypatch, tmp_path):
    archive = tmp_path / "archive.json"
    archive.write_bytes(b"{}")
    alias = tmp_path / "alias.json"
    alias.symlink_to(archive)
    monkeypatch.setattr("sys.argv", [
        str(script), str(archive), str(archive), str(archive), str(alias),
        "--evaluation-sha256", "dummy", "--archive-sha256", "dummy", "--parity-receipt-sha256", "dummy",
    ])
    with pytest.raises(SystemExit) as error:
        audit.main()
    assert error.value.code == 2
    assert archive.read_bytes() == b"{}" and alias.is_symlink()
