"""Test the two-donor opt-in boundary without opening private inputs."""

import csv
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pysam
import pytest


@pytest.fixture
def load(monkeypatch):
    monkeypatch.syspath_prepend(
        str(Path(__file__).parents[1] / "scripts/evosomatic_v41")
    )
    return importlib.import_module


def test_bridge_uses_publisher_tissue_and_donor_not_lab_number(load):
    roster = load("gc_roster")
    files = ["GSM1_91T_rsem.txt.gz", "GSM2_32N_rsem.txt.gz"]
    titles = {"GSM1": "Tumor Pat7", "GSM2": "adjacent Pat7"}
    dna = {k: {"experiment_alias": k, "library_name": k} for k in ("91T", "32N")}
    rna = {k: {"sample_title": v} for k, v in titles.items()}
    result = roster.bridge(files, titles, dna, rna)
    assert result["Pat7"]["N"]["lab"] == "32N"
    assert result["Pat7"]["T"]["gsm"] == "GSM1"
    with pytest.raises(ValueError, match="conflicting"):
        roster.bridge(files + ["GSM2_91T_rsem.txt.gz"], titles, dna, rna)
    with pytest.raises(ValueError, match="tissue"):
        roster.bridge(files, {**titles, "GSM1": "adjacent Pat7"}, dna, rna)
    with pytest.raises(ValueError, match="linkage"):
        roster.bridge(files[1:], titles, dna, rna)


def test_private_launcher_does_not_emit_environment(load, tmp_path):
    relocate = load("gc_prepare").relocate
    source = b"  env = os.environ.copy()\n  logging.info('env = %s', env)\n  run('/opt/tool', env)\n"
    name = "bin/run_deepsomatic.py"
    assert relocate(source, tmp_path, name) == (
        f"  env = os.environ.copy()\n  run('{tmp_path}/tool', env)\n".encode()
    )
    with pytest.raises(ValueError, match="environment logging"):
        relocate(source.replace(b"info", b"debug"), tmp_path, name)


def test_order_independent_two_donor_limit(load):
    allocate = load("gc_roster").allocation
    donors = [f"Pat{i}" for i in range(47)]
    roles = allocate(donors)
    assert allocate(reversed(donors)) == roles
    assert {k: len(v) for k, v in roles.items()} == {
        "pilot": 2,
        "unused_training": 18,
        "calibration_reserve": 10,
        "evaluation_reserve": 17,
    }
    assert {donor for group in roles.values() for donor in group} == set(donors)
    with pytest.raises(ValueError, match="version the roster"):
        allocate(donors[:-1])


def test_fastq_pair_strict_membership_and_checksum(load, tmp_path):
    roster = load("gc_roster")
    raw = load("gc_inputs")
    path = tmp_path / "R_1.fastq.gz"
    path.write_bytes(b"1")
    (tmp_path / "R_2.fastq.gz").write_bytes(b"2")
    names = "R_2.fastq.gz;R_1.fastq.gz"
    row = {
        "run_accession": "R",
        "fastq_bytes": "1;1",
        "fastq_ftp": names,
        "fastq_md5": ";".join(
            hashlib.md5(x, usedforsecurity=False).hexdigest() for x in (b"2", b"1")
        ),
        "library_layout": "PAIRED",
    }
    p = roster.pair(row, tmp_path)
    assert raw.verify(p[0]) == hashlib.sha256(b"1").hexdigest()
    assert roster.pair({**row, "fastq_ftp": names + ";R.fastq.gz"}, tmp_path) is None
    assert roster.pair({**row, "library_layout": "SINGLE"}, tmp_path) is None
    path.write_bytes(b"\0")
    with pytest.raises(ValueError, match="MD5"):
        raw.verify(p[0])


def test_manifest_tampering_and_no_substitution(load, tmp_path, monkeypatch):
    raw = load("gc_inputs")
    prep = load("gc_prepare")
    runs = {}
    for donor in ("one", "two"):
        runs[donor] = {}
        for assay in raw.ASSAYS:
            runs[donor][assay] = []
            for i in range(2):
                name = tmp_path / f"{donor}_{assay}_{i}"
                blob = name.name.encode()
                name.write_bytes(blob)
                runs[donor][assay].append(
                    {
                        "path": str(name),
                        "bytes": len(blob),
                        "md5": hashlib.md5(blob, usedforsecurity=False).hexdigest(),
                    }
                )
    roster = tmp_path / "roster"
    h = raw.write(
        roster, raw.encode({"allocation": {"pilot": list(runs)}, "pilot_inputs": runs})
    )
    monkeypatch.setenv("JOB_CPUS", "1")
    monkeypatch.setattr(raw, "ROSTER", h)
    monkeypatch.setattr(prep, "ROSTER", h)
    folder = tmp_path / "raw"
    raw.stage(roster, folder)
    people = raw.pilot(roster)
    pin = prep.digest(folder / "inputs.json")
    data = prep.samples(folder, people, pin)
    rows = list(csv.DictReader(data.decode().splitlines()))
    assert [r["sample"] for r in rows] == [
        "GC01DN",
        "GC01DT",
        "GC01RT",
        "GC02DN",
        "GC02DT",
        "GC02RT",
    ]
    assert [r["status"] for r in rows] == list("012012")
    assert json.loads((folder / "inputs.json").read_bytes())["fit_allowed"] is False
    with pytest.raises(ValueError, match="source receipt"):
        prep.samples(folder, {**people, "GC01": people["GC02"]}, pin)
    with pytest.raises(ValueError, match="reassignment"):
        prep.samples(folder, {"GC01": people["GC02"], "GC02": people["GC01"]}, pin)
    roster.write_bytes(b"\x00" * roster.stat().st_size)
    with pytest.raises(ValueError, match="checksum"):
        raw.pilot(roster)


def test_normal_first_projection_preserves_tumor_evidence(load, tmp_path):
    columns = load("gc_columns")
    source = tmp_path / "calls.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=200>\n"
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="depth">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="total">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPDN\tPDT\n"
        "chr2\t7\t.\tC\tT\t.\tPASS\t.\tAD:DP\t15,10:25\t23,0:23\n"
    )
    dest = tmp_path / "tumor.vcf.gz"
    columns.tumor_copy(source, dest, "mutect2", "P")
    with pysam.VariantFile(dest) as f:
        assert list(f.header.samples) == ["PDT"]
        rec = next(f.fetch("chr2", 6, 7))
        assert rec.samples[0]["AD"] == (23, 0) and rec.samples[0]["DP"] == 23
    with pytest.raises(ValueError, match="ambiguous"):
        columns.tumor_sample(["PDN", "QDT"], "mutect2", "P")


def test_realignments_must_match_historical_normal_identity(load, tmp_path):
    panel = load("gc_panel")
    controls = []
    files = {}
    for i, s in enumerate(("GC01", "GC02")):
        profile = {
            "normal": np.array([i]),
            "tumor": np.array([i]),
            "rna": np.array([i]),
        }
        controls.append(profile)
        path = tmp_path / (s + ".npz")
        np.savez(path, normal=profile["normal"])
        files[s] = {"panel": panel.digest(path)}
    identity = {
        "passed": True,
        "scope": "dna_only",
        "roster": panel.ROSTER,
        "panel": panel.PANEL,
        "reference": panel.REFERENCE,
        "base": panel.DATASET,
        "files": files,
    }
    panel.write(tmp_path / "identity.json", panel.encode(identity))

    class Compare:
        def compare_panel(self, rows):
            return [
                {"tumor": {"matched": np.array_equal(r["tumor"], r["normal"])}}
                for r in rows
            ]

    checks = panel.check_original(Compare(), tmp_path, controls, list(files))
    assert all(r["matched"] for r in checks.values())
    assert not any(
        r["matched"]
        for r in panel.check_original(
            Compare(), tmp_path, controls[::-1], list(files)
        ).values()
    )
    (tmp_path / "GC01.npz").write_bytes(b"bad")
    with pytest.raises(ValueError, match="checksum"):
        panel.check_original(Compare(), tmp_path, controls, list(files))
