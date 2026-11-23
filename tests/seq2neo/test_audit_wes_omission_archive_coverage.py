from collections import Counter
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_omission_archive_coverage import classify, index_rows, run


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
    frame.write_text('{"reference":"GRCh38","candidates":[{"sample_id":"a","key":["chr1",4,"A","C"]}]}')
    review = tmp_path / "review.json"
    review.write_text(
        '{"reference":"GRCh38","score_blind_selected_rows":[{"sample_id":"a","key":["chr1",4,"A","C"]}]}'
    )
    inventory = tmp_path / "inventory.json"
    inventory.write_text('{"reference":"/ref/GRCh38/Homo_sapiens_assembly38.fasta","shards_provenance":[]}')
    decoder = tmp_path / "decoder"
    decoder.touch()

    with pytest.raises(ValueError, match="exactly four"):
        run(frame, review, inventory, decoder, workers=1)
