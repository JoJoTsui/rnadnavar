"""Verify the exact-site review interface with indexed DNA alignments."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

pysam = pytest.importorskip("pysam")

CLI = (
    Path(__file__).resolve().parents[2]
    / "examples/seq2neo/scripts/review_wes_alt2_templates.py"
)
SOURCE = "PRJNA1_20"
ALTERNATE = "PRJNA2_20"
KEYS = ("sample_id", "CHROM", "POS", "REF", "ALT")


def binding(path):
    return {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def stat_binding(path):
    stat = path.stat()
    return {
        "path": str(path),
        "size": stat.st_size,
        "device": stat.st_dev,
        "inode": stat.st_ino,
        "mtime_ns": stat.st_mtime_ns,
    }


def write_json(path, data):
    path.write_text(json.dumps(data))
    return path


def write_tsv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, delimiter="\t", fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def make_bam(root, role, records):
    path = root / f"{role}.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr2", "LN": 200}],
        "RG": [{"ID": "fixture-a"}, {"ID": "fixture-b"}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for name, flag, start, base, mapq, qual, group, cigar in records:
            read = pysam.AlignedSegment()
            read.query_name = name
            read.flag = flag
            read.reference_id = read.next_reference_id = 0
            read.reference_start = read.next_reference_start = start
            read.mapping_quality = mapq
            read.cigarstring = cigar
            index = 29 - start + (5 if cigar.startswith("5S") else 0)
            read.query_sequence = "A" * index + base + "A" * (39 - index)
            read.query_qualities = [40] * index + [qual] + [40] * (39 - index)
            read.set_tag("RG", group)
            bam.write(read)
    pysam.index(str(path))
    index = path.with_suffix(".bam.bai")
    return {
        "alignment": stat_binding(path),
        "index": {**stat_binding(index), **binding(index)},
    }


def case(root, *, paired_name="paired-read"):
    reference = root / "ref.fa"
    reference.write_text(">chr2\n" + "A" * 200 + "\n")
    pysam.faidx(str(reference))
    records = [
        (paired_name, 99, 7, "C", 60, 40, "fixture-a", "40M"),
        (paired_name, 147, 8, "C", 60, 40, "fixture-a", "40M"),
        ("paired-read", 99, 9, "C", 60, 40, "fixture-b", "40M"),
        ("conflict", 99, 10, "C", 60, 40, "fixture-a", "40M"),
        ("conflict", 147, 11, "A", 60, 40, "fixture-a", "40M"),
        ("exclude-secondary", 99 | 256, 12, "C", 60, 40, "fixture-a", "40M"),
        ("exclude-duplicate", 99 | 1024, 13, "C", 60, 40, "fixture-a", "40M"),
        ("exclude-improper", 97, 14, "C", 60, 40, "fixture-a", "40M"),
        ("exclude-mapq", 99, 15, "C", 19, 40, "fixture-a", "40M"),
        ("*", 99, 16, "C", 60, 19, "fixture-a", "40M"),
        ("soft-terminal", 99, 29, "C", 60, 40, "fixture-a", "35M5S"),
    ]
    bams = {
        "source_tumor": make_bam(root, "source_tumor", records),
        "source_normal": make_bam(root, "source_normal", []),
        "alternate_tumor": make_bam(root, "alternate_tumor", records),
        "alternate_normal": make_bam(
            root,
            "alternate_normal",
            [
                ("reference-only", 99, 9, "A", 60, 40, "fixture-a", "40M"),
            ],
        ),
    }
    train = write_json(
        root / "train.json",
        {
            "schema_version": 1,
            "samples": [
                {
                    "sample_id": sample,
                    "sample_pool": "train_pool",
                    **{
                        f"{role}_dna" if role == "normal" else "tumor_dna": bams[
                            f"{group}_{role}"
                        ]["alignment"]["path"]
                        for role in ("tumor", "normal")
                    },
                }
                for sample, group in ((SOURCE, "source"), (ALTERNATE, "alternate"))
            ],
        },
    )
    reserved = write_json(root / "reserved.json", {"schema_version": 1, "samples": []})
    packet = root / "packet"
    packet.mkdir()
    prior_rows = []
    for pos in (30, 120):
        prior_rows.append(
            dict(
                zip(KEYS, (SOURCE, "chr2", str(pos), "A", "C")),
                alternate_sample_id=ALTERNATE,
                required_zero_alt_depth_95="36",
                source_tumor_depth="20",
                source_tumor_alt="2",
                source_tumor_status="alt_observed",
                alternate_tumor_depth="40",
                alternate_tumor_alt="2" if pos == 30 else "0",
                alternate_tumor_status="alt_observed"
                if pos == 30
                else "zero_alt_at_or_above_depth",
                alternate_normal_depth="30",
                alternate_normal_alt="0",
                alternate_normal_status="zero_alt",
                review_state="specimen_linkage_and_independent_review_required",
            )
        )
    observations = packet / "observations.tsv"
    write_tsv(observations, prior_rows)
    queue = root / "queue.tsv"
    write_tsv(
        queue,
        [
            {**row, "lead": lead}
            for row, lead in zip(
                prior_rows,
                ("positive_corroboration_lead", "adequately_covered_zero_lead"),
                strict=True,
            )
        ],
    )
    write_json(
        packet / "receipt.json",
        {
            "schema": "wes_alt2_exploratory_review_packet.v1",
            "adjudication": "not_performed",
            "training_approved": False,
            "reference": {
                **binding(reference),
                "build": "GRCh38",
                "fasta_sha256": binding(reference)["sha256"],
                "fai_sha256": binding(reference.with_suffix(".fa.fai"))["sha256"],
            },
            "inputs": {
                "sample_pools": {
                    "train_pool": binding(train),
                    "reserved": binding(reserved),
                },
                "pairs": {
                    SOURCE: {
                        "alternate_sample_id": ALTERNATE,
                        **{
                            key: value
                            for key, value in bams.items()
                            if key != "source_normal"
                        },
                    }
                },
            },
            "outputs": {
                "observations.tsv": {
                    "rows": len(prior_rows),
                    "sha256": binding(observations)["sha256"],
                }
            },
        },
    )
    return packet, queue


def invoke(tmp_path, packet, queue):
    return subprocess.run(
        [
            sys.executable,
            CLI,
            "--queue",
            queue,
            "--packet-dir",
            packet,
            "--outdir",
            tmp_path / "results",
        ],
        capture_output=True,
        text=True,
        check=False,
    )


def test_counts_read_geometry_and_templates_without_publishing_names(tmp_path):
    result = invoke(tmp_path, *case(tmp_path))
    assert result.returncode == 0, result.stderr
    output = tmp_path / "results/templates.tsv"
    with output.open() as stream:
        rows = {
            (row["POS"], row["role"]): row
            for row in csv.DictReader(stream, delimiter="\t")
        }
    assert len(rows) == 8
    source = rows["30", "source_tumor"]
    assert {
        field: source[field]
        for field in (
            "usable_depth",
            "alt_records",
            "alt_templates",
            "both_alt_mates_templates",
            "conflicting_templates",
            "alt_terminal_records",
            "alt_forward_records",
            "alt_reverse_records",
            "alt_soft_clipped_records",
            "prior_baq_alt",
        )
    } == {
        "usable_depth": "6",
        "alt_records": "5",
        "alt_templates": "4",
        "both_alt_mates_templates": "1",
        "conflicting_templates": "1",
        "alt_terminal_records": "1",
        "alt_forward_records": "4",
        "alt_reverse_records": "1",
        "alt_soft_clipped_records": "1",
        "prior_baq_alt": "2",
    }
    assert rows["30", "alternate_normal"]["alt_records"] == "0"
    assert rows["120", "source_tumor"]["status"] == "no_usable_base"
    assert rows["120", "source_tumor"]["alt_records"] == ""
    assert rows["30", "source_normal"]["prior_baq_alt"] == ""
    assert "paired-read" not in output.read_text()
    receipt = json.loads((output.parent / "receipt.json").read_text())
    assert receipt["outputs"][output.name] == {
        "rows": 8,
        "sha256": binding(output)["sha256"],
    }
    assert receipt["training_approved"] is False


def test_refuses_changed_queue_observation_before_writing(tmp_path):
    packet, queue = case(tmp_path)
    queue.write_text(queue.read_text().replace("alt_observed", "tampered", 1))
    result = invoke(tmp_path, packet, queue)
    assert result.returncode == 1
    assert "differs from the prior observation" in result.stderr
    assert not (tmp_path / "results").exists()


def test_refuses_missing_template_name_for_accepted_pair(tmp_path):
    result = invoke(tmp_path, *case(tmp_path, paired_name="*"))
    assert result.returncode == 1
    assert "missing query name at chr2:30" in result.stderr
    assert not (tmp_path / "results").exists()
