from collections import Counter
import sys
import subprocess
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_omission_archive_coverage import check_prior_state, classify, index_rows, run


def test_grouped_alt_and_other_ref_do_not_establish_exact_emission():
    hits = Counter({("A", "C,G", 0): 2, ("T", "G", 0): 1})
    assert classify(hits, "A", "G") == ("other_at_start", {})
    hits.update({("A", "G", 0): 3, ("A", "G", 2): 1})
    assert classify(hits, "A", "G") == ("exact_single_alt", {0: 3, 2: 1})
    assert classify({}, "A", "G") == ("no_start", {})


def test_duplicate_frozen_occurrence_fails_closed():
    row = {"sample_id": "a", "key": ["chr1", 4, "A", "C"]}
    with pytest.raises(ValueError, match="Duplicate frozen key"):
        index_rows([row, row])


def test_incomplete_shard_inventory_cannot_report_absence(tmp_path):
    frame = tmp_path / "frame.json"
    frame.write_text('{"reference":"GRCh38","candidates":[{"sample_id":"a","key":["chr1",4,"A","C"],"archive_state":"absent"}]}')
    review = tmp_path / "review.json"
    review.write_text(
        '{"reference":"GRCh38","score_blind_selected_rows":[{"sample_id":"a","key":["chr1",4,"A","C"],"archive_state":"absent"}]}'
    )
    inventory = tmp_path / "inventory.json"
    inventory.write_text('{"reference":"/ref/GRCh38/Homo_sapiens_assembly38.fasta","shards_provenance":[]}')
    decoder = tmp_path / "decoder"
    decoder.touch()

    with pytest.raises(ValueError, match="exactly four"):
        run(frame, review, inventory, decoder, workers=1)


@pytest.mark.parametrize(("prior", "observed"), [("exact", "no_start"), ("absent", "exact_single_alt")])
def test_prior_exact_measurement_cannot_change(prior, observed):
    with pytest.raises(ValueError, match="conflicts with prior measurement"):
        check_prior_state(prior, observed, ("a", "chr1", 4, "A", "C"))


def test_cli_refuses_to_overwrite_earlier_output(tmp_path):
    script = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/audit_wes_omission_archive_coverage.py"
    output = tmp_path / "existing.json"
    output.write_text("prior receipt")
    result = subprocess.run(
        [sys.executable, str(script), "frame", "review", "inventory", "decoder", str(output)],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert "Output already exists" in result.stderr
    assert output.read_text() == "prior receipt"
