"""Behavior of the low-support workflow Somatic evidence audit."""

import csv
import gzip
import hashlib
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/audit_wes_alt2_low_support_positives.py"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value))
    return path


@pytest.fixture
def case(tmp_path):
    pysam = pytest.importorskip("pysam")
    samtools = shutil.which("samtools")
    if samtools is None:
        pytest.skip("requires the local samtools indexed BAM reader")
    root = tmp_path
    source, alternate, reserved = "PRJNA100_1", "PRJNA200_1", "PRJNA300_2"
    rng = random.Random(42)
    sequence = "".join(rng.choices("ACGT", k=640))
    ref = root / "reference.fa"
    ref.write_text(f">chr2\n{sequence}\n")
    pysam.faidx(str(ref))
    fai = Path(str(ref) + ".fai")

    def alt_at(pos):
        return next(base for base in "ACGT" if base != sequence[pos - 1])

    def make_bam(alias, role, sizes):
        path = root / f"{alias}.{role}.bam"
        with pysam.AlignmentFile(str(path), "wb", header={
            "HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr2", "LN": len(sequence)}],
        }) as stream:
            for pos, depth, alt_count in sizes:
                start = pos - 31
                subseq = sequence[start:start + 61]
                alt_seq = subseq[:30] + alt_at(pos) + subseq[31:]
                for number in range(depth):
                    read = pysam.AlignedSegment(stream.header)
                    read.query_name = f"{pos}-{number}"
                    read.flag = 99
                    read.reference_id = 0
                    read.reference_start = start
                    read.mapping_quality = 60
                    read.cigarstring = "61M"
                    read.query_sequence = alt_seq if number < alt_count else subseq
                    read.query_qualities = pysam.qualitystring_to_array("I" * 61)
                    read.next_reference_id = 0
                    read.next_reference_start = start + 150
                    stream.write(read)
        pysam.index(str(path))
        return str(path)

    def make_vcf(alias, positions):
        path = root / f"{alias}.vcf.gz"
        with gzip.open(path, "wt") as stream:
            stream.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for pos in positions:
                stream.write(f"chr2\t{pos}\t.\t{sequence[pos-1]}\t{alt_at(pos)}\t.\tSomatic\t.\n")
            if alias == source:
                stream.write("chr1\t7\t.\tG\tA\t.\tSomatic\t.\n")
        return path

    src, alt = make_vcf(source, (100, 240, 380, 520)), make_vcf(alternate, (100, 380))
    cases = {
        source: {
            "vcf": str(src),
            "tumor_dna": make_bam(source, "tumor", [(100, 21, 2), (240, 20, 2), (380, 20, 2), (520, 20, 3)]),
            "normal_dna": make_bam(source, "normal", [(100, 20, 0), (240, 20, 0), (380, 19, 0), (520, 20, 0)]),
        },
        alternate: {
            "vcf": str(alt),
            "tumor_dna": make_bam(alternate, "tumor", [(100, 21, 2)]),
            "normal_dna": make_bam(alternate, "normal", [(100, 20, 0), (240, 20, 0)]),
        },
    }
    train = write_json(root / "train.json", {"schema_version": 1, "training_approved": False, "samples": [
        {"sample_id": alias, "sample_pool": "train_pool", **artifacts} for alias, artifacts in cases.items()
    ]})
    held = write_json(root / "reserved.json", {"schema_version": 1, "training_approved": False, "samples": [
        {"sample_id": reserved, "sample_pool": "reserved"}
    ]})
    patient = root / "patients.tsv"
    patient.write_text("sample_id\tproject_id\tpatient_id\n" f"{source}\tPRJNA100\tdonor1\n"
                       f"{alternate}\tPRJNA200\tdonor1\n{reserved}\tPRJNA300\tdonor2\n")
    split = write_json(root / "split.json", {"split_readiness": {
        role: {"path": str(path), "sha256": sha(path)}
        for role, path in (("train_pool", train), ("reserved_pool", held), ("patient_manifest", patient))
    }})
    out = root / "result"
    argv = [sys.executable, str(SCRIPT), "--split-plan", str(split), "--split-plan-sha256", sha(split),
            "--source-sample", source, "--alternate-sample", alternate, "--source-vcf-sha256", sha(src),
            "--alternate-vcf-sha256", sha(alt), "--reference", str(ref), "--reference-sha256", sha(ref),
            "--reference-fai-sha256", sha(fai), "--outdir", str(out), "--samtools", samtools]
    return argv, out, split, patient, alt


def test_source_census_and_independent_pileups_separate_low_support_leads(case):
    argv, out, _, _, _ = case
    result = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    doc = json.loads((out / "summary.json").read_text())
    assert doc["source"]["whole_vcf_somatic_records"] == 5
    assert doc["source"]["train_somatic_snv_count"] == doc["source"]["recounted_train_somatic_snv_count"] == 4
    assert doc["source"]["complete_census"]
    assert doc["source"]["primary_baq_low_support_count"] == 2
    assert doc["alternate"]["read_evidence_status"] == {"adequate_exact_alt": 1, "no_usable_pileup": 1}
    assert doc["admitted_positive_rows"] == 0 and doc["training_approved"] is False
    with (out / "observations.tsv").open() as stream:
        rows = {int(row["POS"]): row for row in csv.DictReader(stream, delimiter="\t")}
    first = rows[100]
    assert first["source_tumor_alt"] == "2" and first["source_normal_alt"] == "0"
    assert first["alternate_workflow_filter"] == "Somatic"
    assert rows[240]["alternate_workflow_filter"] == "no_record"
    assert rows[240]["alternate_tumor_depth"] == ""
    assert rows[380]["source_screen_status"] == "insufficient_normal"
    assert rows[520]["source_screen_status"] == "tumor_not_alt2"
    assert doc["outputs"]["observations.tsv"]["sha256"] == sha(out / "observations.tsv")


@pytest.mark.parametrize(("failure", "diagnostic"), [
    ("held_donor", "outside reserved"),
    ("unbound_vcf", "SHA-256 mismatch"),
])
def test_failure_leaves_no_audit_packet(case, failure, diagnostic):
    argv, out, split, patient, alternate_vcf = case
    if failure == "held_donor":
        patient.write_text(patient.read_text().replace("donor2", "donor1"))
        report = json.loads(split.read_text())
        report["split_readiness"]["patient_manifest"]["sha256"] = sha(patient)
        write_json(split, report)
        argv[argv.index("--split-plan-sha256") + 1] = sha(split)
    else:
        alternate_vcf.write_bytes(alternate_vcf.read_bytes() + b"tampered")
    result = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert result.returncode == 2
    assert diagnostic in result.stderr
    assert not out.exists()
