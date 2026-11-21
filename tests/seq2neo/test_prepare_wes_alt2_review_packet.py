"""Exercise the review-packet CLI on real, indexed synthetic alignments."""

import csv
import gzip
import hashlib
import json
import random
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


CLI = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/prepare_wes_alt2_review_packet.py"
SAMPLE = "PRJNA1_20"
SAMTOOLS = shutil.which("samtools")
pytestmark = pytest.mark.skipif(SAMTOOLS is None, reason="samtools required for BAM fixture")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_file(path, data):
    path.write_text(json.dumps(data))
    return path


def samtools(*args):
    subprocess.run([SAMTOOLS, *args], check=True, capture_output=True, text=True)


def make_bam(tmp_path, name, records):
    sam = tmp_path / f"{name}.sam"
    bam = tmp_path / f"{name}.bam"
    sam.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:180\n" + "".join(records))
    samtools("view", "-b", "-o", bam, sam)
    samtools("index", bam)
    return bam


def fixture(tmp_path):
    inventory = tmp_path / "inventory"
    inventory.mkdir()
    columns = ("sample_id", "CHROM", "POS", "REF", "ALT", "project_id", "depth_band", "stratum",
               "screen_eligibility", "admission", "candidate_membership", "alt_agreement",
               "precap_td_depth", "precap_td_alt", "precap_td_vaf")
    rows = [(SAMPLE, "chr2", pos, "A", alt, "PRJNA1", "20_39", "EVO_ALT2_5_12", "primary",
             "unassessed", membership, agreement, 25, 2, .08)
            for pos, alt, membership, agreement in (
                (30, "C", "exact_match", "both_alt2"),
                (30, "G", "exact_match", "both_alt2"),
                (120, "C", "exact_match", "both_alt2"),
                (130, "C", "known_miss", "unmeasured"),
            )]
    outputs = {}
    for name, data in (("inventory.tsv.gz", rows), ("normal_uninformative.tsv.gz", [])):
        path = inventory / name
        with gzip.open(path, "wt", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(columns)
            writer.writerows(data)
        outputs[name] = {"sha256": sha(path), "rows": len(data)}

    reference = tmp_path / "chr2.fa"
    rng = random.Random(42)
    sequence = rng.choices("ACGT", k=180)
    for pos in (30, 120, 130):
        sequence[pos - 1] = "A"
    genome = "".join(sequence)
    reference.write_text(">chr2\n" + genome + "\n")
    samtools("faidx", reference)
    json_file(inventory / "receipt.json", {
        "schema": "wes_alt2_inventory_receipt.v1",
        "reference": {"build": "GRCh38", "fasta_sha256": sha(reference)},
        "train_contigs": [f"chr{i}" for i in range(2, 21)],
        "inputs": {"samples": {SAMPLE: {}}},
        "outputs": outputs,
    })

    def segment(name, start, seq, flag=0, mate="*", mate_start=0, tlen=0):
        return (f"{name}\t{flag}\tchr2\t{start}\t60\t40M\t{mate}\t{mate_start}\t{tlen}\t"
                f"{seq}\t{'I' * 40}\n")

    mutant = genome[:29] + "C" + genome[30:]
    source = make_bam(tmp_path, "source", [
        segment("pair", 10, mutant[9:49], 99, "=", 20, 50),
        segment("pair", 20, mutant[19:59], 147, "=", 10, -50),
    ])
    alternate = make_bam(tmp_path, "alternate", [segment("reference", 10, genome[9:49])])
    normal = make_bam(tmp_path, "normal", [segment("normal", 10, genome[9:49])])
    pairs = json_file(tmp_path / "pairs.json", {
        "schema": "wes_alt2_review_pairs.v1",
        "pairs": [{"sample_id": SAMPLE, "alternate_sample_id": "PRJNA2_20", "source_tumor": str(source),
                   "alternate_tumor": str(alternate), "alternate_normal": str(normal)}],
    })
    return inventory, reference, pairs


def invoke(tmp_path, inventory, reference, pairs):
    return subprocess.run(
        [sys.executable, CLI, "--inventory-dir", inventory, "--pairs", pairs, "--reference", reference,
         "--outdir", tmp_path / "packet", "--samtools", SAMTOOLS],
        capture_output=True, text=True, check=False,
    )


def test_reports_exact_alleles_and_keeps_missing_distinct(tmp_path):
    result = invoke(tmp_path, *fixture(tmp_path))
    assert result.returncode == 0, result.stderr
    packet = tmp_path / "packet"
    table = packet / "observations.tsv"
    with table.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert [(row["POS"], row["ALT"]) for row in rows] == [("30", "C"), ("30", "G"), ("120", "C")]
    assert (rows[0]["source_tumor_depth"], rows[0]["source_tumor_alt"]) == ("1", "1")
    assert (rows[1]["source_tumor_depth"], rows[1]["source_tumor_alt"]) == ("1", "0")
    assert rows[0]["alternate_tumor_status"] == "zero_alt_below_depth"
    assert rows[0]["required_zero_alt_depth_95"] == "36"
    assert rows[2]["alternate_tumor_status"] == "no_pileup"
    assert rows[2]["alternate_tumor_alt"] == ""
    receipt = json.loads((packet / "receipt.json").read_text())
    assert receipt["schema"] == "wes_alt2_exploratory_review_packet.v1"
    assert receipt["adjudication"] == "not_performed"
    assert receipt["outputs"]["observations.tsv"] == {"rows": 3, "sha256": sha(table)}


def test_rejects_changed_inventory_without_publishing(tmp_path):
    inventory, reference, pairs = fixture(tmp_path)
    with (inventory / "inventory.tsv.gz").open("ab") as stream:
        stream.write(b"changed")
    result = invoke(tmp_path, inventory, reference, pairs)
    assert result.returncode == 1
    assert "SHA-256 mismatch" in result.stderr
    assert not (tmp_path / "packet").exists()
