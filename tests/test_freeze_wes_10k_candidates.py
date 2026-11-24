from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pytest

bin_dir = Path(__file__).parents[1] / "bin"
spec = importlib.util.spec_from_file_location("freeze_wes_10k", bin_dir / "freeze_wes_10k_candidates.py")
audit = importlib.util.module_from_spec(spec)
sys.path.insert(0, str(bin_dir))
try:
    spec.loader.exec_module(audit)
finally:
    sys.path.pop(0)


def test_cache_scan_filters_raw_and_canonical_alleles(tmp_path):
    folder = tmp_path / "common_metadata"
    shard = folder / "shard"
    shard.mkdir(parents=True)
    sites = np.array([(8, b"A", b"C", 10, b"G", b"T")], dtype=[
        ("raw_pos", "<i8"), ("raw_ref", "S1"), ("raw_alt", "S1"),
        ("pos", "<i8"), ("ref", "S1"), ("alt", "S1"),
    ])
    data = shard / "sites.npy"
    np.save(data, sites)
    stamp = sha256(data.read_bytes()).hexdigest()
    top = folder / "manifest.json"
    top.write_text(json.dumps({"shards": [{"chrom": "chr2", "path": "shard", "sites": 1,
                                          "files": {"sites.npy": {"sha256": stamp}}}]}))
    record = {"sample_id": "s", "path": str(tmp_path),
              "common_metadata_manifest_sha256": sha256(top.read_bytes()).hexdigest()}
    hit, pins = audit.scan_sample(record, {"chr2": {(9, "A", "C"), (11, "G", "T"), (9, "A", "T")}})
    assert hit == {("s", "chr2", 9, "A", "C"), ("s", "chr2", 11, "G", "T")}
    assert pins == {str(data): stamp}
    data.write_bytes(b"changed")
    with pytest.raises(ValueError, match="digest"):
        audit.scan_sample(record, {"chr2": {(9, "A", "C")}})
