"""CLI behavior of the bounded v3.5 template support audit."""

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/audit_wes_alt2_candidate_templates.py"
SOURCE, ALTERNATE, RESERVED = "P1_1", "P2_1", "P3_2"


def binding(path):
    return {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def record(path, document):
    path.write_text(json.dumps(document))
    return binding(path)


@pytest.fixture
def case(tmp_path):
    pysam = pytest.importorskip("pysam")
    bam = tmp_path / "tumor.bam"
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr2", "LN": 400}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as stream:
        for pos in range(10, 201, 10):
            for name, flag in (("first", 99), ("second" if pos == 10 else "first", 147)):
                read = pysam.AlignedSegment(stream.header)
                read.query_name, read.flag = f"{pos}-{name}", flag
                read.reference_id = read.next_reference_id = 0
                read.reference_start = read.next_reference_start = pos - 4
                read.mapping_quality = 60
                read.cigarstring = "7M"
                read.query_sequence = "AAAAAAA" if pos == 20 and flag == 147 else "AAATAAA"
                read.query_qualities = pysam.qualitystring_to_array("IIIIIII")
                stream.write(read)
    pysam.index(str(bam))
    train = record(tmp_path / "train.json", {"schema_version": 1, "samples": [
        {"sample_pool": "train_pool", "sample_id": SOURCE, "tumor_dna": str(bam)},
        {"sample_pool": "train_pool", "sample_id": ALTERNATE},
    ]})
    held = record(tmp_path / "held.json", {"schema_version": 1, "samples": [
        {"sample_pool": "reserved", "sample_id": RESERVED},
    ]})
    patients = tmp_path / "patients.tsv"
    patients.write_text(f"sample_id\tproject_id\tpatient_id\n{SOURCE}\tP1\ta\n{ALTERNATE}\tP2\ta\n{RESERVED}\tP3\tb\n")
    split_doc = {"split_readiness": {"train_pool": train, "reserved_pool": held, "patient_manifest": binding(patients)}}
    split = record(tmp_path / "split.json", split_doc)
    inventory = tmp_path / "inventory.tsv.gz"
    with gzip.open(inventory, "wt") as stream:
        stream.write("sample_id\tCHROM\tPOS\tREF\tALT\tdepth_band\tstratum\tscreen_eligibility\t"
                     "candidate_membership\tcandidate_td_alt\talt_agreement\tprecap_td_depth\tprecap_td_alt\tprecap_td_vaf\n")
        for pos in reversed(range(10, 211, 10)):
            status = "primary" if pos <= 200 else "normal_uninformative"
            stream.write(f"{SOURCE}\tchr2\t{pos}\tA\tT\t20_39\tEVO_ALT2_5_12\t{status}\texact_match\t2\tboth_alt2\t30\t2\t0.066667\n")
    inventory_binding = binding(inventory)
    receipt = record(tmp_path / "receipt.json", {
        "schema": "wes_alt2_inventory_receipt.v1", "reference": {"build": "GRCh38"},
        "outputs": {inventory.name: {"sha256": inventory_binding["sha256"], "rows": 21}},
    })
    doc = {"split_plan": split, "inventory": inventory_binding, "inventory_receipt": receipt,
           "pairs": [{"source": SOURCE, "alternate": ALTERNATE}]}
    return tmp_path, doc, split_doc, patients


def invoke(root, doc):
    inputs = record(root / "inputs.json", doc)
    out = root / "out"
    result = subprocess.run([sys.executable, str(SCRIPT), "--inputs", inputs["path"],
                             "--inputs-sha256", inputs["sha256"], "--outdir", str(out)],
                            capture_output=True, text=True, check=False)
    return result, out


def test_hash_selection_and_template_support(case):
    root, doc, _, _ = case
    result, out = invoke(root, doc)
    assert result.returncode == 0, result.stderr
    table = out / "templates.tsv"
    with table.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    expected = {10, 20, 30, 60, 70, 80, 90, 100, 120, 130, 140, 150, 160, 170, 180, 190}
    assert {int(row["POS"]) for row in rows} == expected
    assert len(rows) == 16
    first = next(row for row in rows if row["POS"] == "10")
    assert first["support"] == "two_distinct_templates"
    assert first["alt_records"] == first["alt_templates"] == "2"
    lower_support = next(row for row in rows if row["POS"] == "20")
    assert lower_support["alt_records"] == "1" and lower_support["support"] == "read_policy_discordance"
    mates = [row for row in rows if row["POS"] not in {"10", "20"}]
    assert {row["support"] for row in mates} == {"redundant_mates"}
    assert {row["alt_templates"] for row in mates} == {"1"}
    receipt = json.loads((out / "receipt.json").read_text())
    assert receipt["samples"][SOURCE]["eligible_rows"] == 20
    assert receipt["samples"][SOURCE]["support"] == {
        "read_policy_discordance": 1, "redundant_mates": 14, "two_distinct_templates": 1,
    }
    assert receipt["admitted_rows"] == 0 and receipt["training_approved"] is False
    assert receipt["outputs"]["templates.tsv"] == {"rows": 16, "sha256": binding(table)["sha256"]}


def test_rejects_donor_present_in_reserved_pool(case):
    root, doc, split_doc, patients = case
    patients.write_text(patients.read_text().replace(f"{RESERVED}\tP3\tb", f"{RESERVED}\tP3\ta"))
    split_doc["split_readiness"]["patient_manifest"] = binding(patients)
    doc["split_plan"] = record(root / "split.json", split_doc)
    result, out = invoke(root, doc)
    assert result.returncode == 2
    assert "reserved" in result.stderr
    assert not out.exists()
