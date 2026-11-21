"""Verify native residual geometry and matched outcomes through the CLI."""

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/review_wes_alt2_residual_mechanisms.py"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, sort_keys=True))
    return path


@pytest.fixture
def panel(tmp_path):
    pysam = pytest.importorskip("pysam")
    root = tmp_path
    native = root / "native"
    for path in (native / "recount", native / "calls"):
        path.mkdir(parents=True, exist_ok=True)

    def allele(pos):
        return ["chr1", pos, "A", "G"]

    fasta = root / "reference.fa"
    fasta.write_text(">chr1\n" + "A" * 160 + "\n")
    pysam.faidx(str(fasta))
    fai = root / "reference.fa.fai"
    index = write_json(root / "reference-index.json", {"sha256": sha(fai), "reference_sha256": sha(fasta)})

    site_positions = [30, 50, 70, 90]
    aligns = {}
    giab = root / "seqc2-verified-manifest.tsv"
    with giab.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("path", "pair_id", "role", "data_type", "bytes", "md5", "verification"))
        for library in ("IL", "FD", "LL"):
            for role in ("tumor", "normal"):
                prefix = f"WES_{library}_1"
                bam = root / f"{library}-{role}.bam"
                with pysam.AlignmentFile(
                    str(bam), "wb", header={"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 160}]},
                ) as out:
                    for pos in site_positions:
                        if (library, role, pos) == ("LL", "tumor", 70):
                            continue
                        for number in range(20):
                            special = (library, role, pos) == ("LL", "tumor", 30)
                            n_alt = 2 if role == "tumor" or library == "IL" and pos == 30 else 0
                            calls = [(99, "G" if number < n_alt else "A")]
                            if number == 0 and special:
                                # Two ALT-bearing templates, one conflicts with its REF mate.
                                calls.append((147, "A"))
                            for flag, base in calls:
                                read = pysam.AlignedSegment(out.header)
                                read.query_name = f"site{pos}-read{number}"
                                read.flag = flag
                                read.reference_id = 0
                                read.reference_start = pos - 6
                                read.mapping_quality = 60
                                read.cigarstring = "11M"
                                read.query_sequence = "AAAAA" + base + "AAAAA"
                                read.query_qualities = pysam.qualitystring_to_array("I" * 11)
                                read.next_reference_id = 0
                                read.next_reference_start = pos - 6
                                out.write(read)
                pysam.index(str(bam))
                bai = Path(str(bam) + ".bai")
                aligns[library, role] = (bam, bai)
                for kind, path in (("bam", bam), ("bai", bai)):
                    writer.writerow((path, prefix, role, kind, path.stat().st_size,
                                     hashlib.md5(path.read_bytes()).hexdigest(), "md5"))

    base_plan = write_json(native / "frozen-plan.json", {
        "schema": "wes_alt2_native_il_panel.v1", "reference": "GRCh38", "truth": [allele(50), allele(70)],
        "other_truth": [], "challenge": [allele(30), allele(90)],
    })
    vcf = native / "calls/somatic.vcf.gz"
    with gzip.open(vcf, "wt") as out:
        for pos in site_positions:
            out.write(f"chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\n")
    calls = write_json(native / "calls/manifest.json", {
        "schema": "evosomatic.calls.v1", "status": "COMPLETE", "files": {"somatic.vcf.gz": sha(vcf)},
    })
    counts = native / "recount/counts.tsv"
    with counts.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("CHROM", "POS", "REF", "ALT", "tumor_depth", "tumor_alt", "normal_depth", "normal_alt"))
        for pos, alt, depth in ((30, 3, 20), (50, 3, 22), (70, 4, 21), (90, 1, 20)):
            writer.writerow((*allele(pos), depth, alt, 20, 0))

    def binding(path):
        return {"path": str(path), "sha256": sha(path), "size": path.stat().st_size}

    recount = write_json(native / "recount/receipt.json", {
        "schema": "wes_alt2_native_il_recount.v1", "reference": "GRCh38",
        "plan_sha256": sha(base_plan), "counts_sha256": sha(counts), "reference_fai_sha256": sha(fai),
        "bindings": {f"{role}_dna": {"alignment": {"path": str(aligns["IL", role][0])},
                                    "index": {"path": str(aligns["IL", role][1]),
                                              "sha256": sha(aligns["IL", role][1])}}
                     for role in ("tumor", "normal")},
    })
    evaluation = write_json(native / "evaluation.json", {
        "schema": "wes_alt2_native_il_replay.v1", "reference": "GRCh38",
        "inputs": {"plan": binding(base_plan), "calls": binding(calls),
                   "recount": {"table": binding(counts), "receipt": binding(recount)}},
        "all_scoped_calls": {"intervention": {"fp": 2, "tp": 2, "fn": 0, "indeterminate": 0}},
        "removed_calls": [],
    })
    sealed_inputs = (base_plan, vcf, calls, counts, recount, evaluation)
    seal = native / "SHA256SUMS"
    seal.write_text("".join(f"{sha(p)}  {p}\n" for p in sealed_inputs))
    pair = "chr1:30:A:G"
    rows = [{"allele": allele(pos), "group": group, "pair": pair if pos != 90 else None,
             "stratum": "ALT>2" if pos != 90 else "ALT<2", "il_baq_alt": alt, "il_baq_depth": depth}
            for pos, group, alt, depth in ((30, "residual", 3, 20), (50, "truth_control", 3, 22),
                                           (70, "truth_control", 4, 21), (90, "residual", 1, 20))]
    plan = write_json(root / "frozen-plan.json", {
        "schema": "wes_alt2_residual_replication_plan.v1", "reference": "GRCh38",
        "giab_manifest": str(giab), "reference_fai": str(fai), "rows": rows,
        "policy": {"minimum_templates": 20, "minimum_concordant_alt_templates": 2,
                   "alternate_libraries": ["FD", "LL"]},
        "inputs": {str(p): sha(p) for p in (*sealed_inputs, seal, giab, index, fai)},
    })
    out = root / "out"
    argv = [sys.executable, str(SCRIPT), "--plan", str(plan), "--plan-sha256", sha(plan),
            "--outdir", str(out)]
    return argv, out, plan, aligns


def test_collects_six_roles_for_each_site_and_keeps_conflicts_and_missing_distinct(panel):
    argv, out, _, _ = panel
    run = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert run.returncode == 0, run.stderr
    with (out / "geometry.tsv").open() as f:
        rows = {(int(r["POS"]), r["library"], r["role"]): r for r in csv.DictReader(f, delimiter="\t")}
    assert len(rows) == 4 * 6
    assert rows[30, "LL", "tumor"]["alt_templates"] == "2"
    assert rows[30, "LL", "tumor"]["concordant_alt_templates"] == "1"
    assert rows[70, "LL", "tumor"]["usable_templates"] == ""
    report = json.loads((out / "summary.json").read_text())
    assert report["primary"]["residual"] == {
        "denominator": 1, "replicated": 0, "assessed_without_dual_support": 1, "unassessed": 0,
    }
    assert report["primary"]["truth_control"] == {
        "denominator": 2, "replicated": 1, "assessed_without_dual_support": 0, "unassessed": 1,
    }
    assert report["matched_pairs"][0]["secondary_normal"] == "support_observed"
    assert len(report["inputs"]["alignments"]) == 6
    assert report["outputs"]["geometry.tsv"]["rows"] == 24
    assert report["outputs"]["geometry.tsv"]["sha256"] == sha(out / "geometry.tsv")


@pytest.mark.parametrize(("breakage", "diagnostic"), [
    ("missing_control", "matching"),
    ("corrupt_index", "index MD5 mismatch"),
    ("edited_sealed_receipt", "input checksum mismatch"),
])
def test_invalid_native_evidence_does_not_publish(panel, breakage, diagnostic):
    argv, out, plan, aligns = panel
    if breakage == "missing_control":
        data = json.loads(plan.read_text())
        data["rows"].pop(1)
        write_json(plan, data)
        argv[argv.index("--plan-sha256") + 1] = sha(plan)
    elif breakage == "corrupt_index":
        index = aligns["FD", "normal"][1]
        data = index.read_bytes()
        index.write_bytes(bytes((data[0] ^ 1,)) + data[1:])
    else:
        receipt = plan.parent / "native" / "recount" / "receipt.json"
        receipt.write_bytes(receipt.read_bytes() + b"\n")
    run = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert run.returncode == 2
    assert diagnostic in run.stderr
    assert not out.exists()
