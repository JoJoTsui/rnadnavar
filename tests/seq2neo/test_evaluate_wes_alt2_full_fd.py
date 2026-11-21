"""Exercise the paired full FD report at its CLI boundary."""

import gzip
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from test_replay_wes_alt2_native_il import (
    digest,
    panel,  # noqa: F401 - pytest fixture
    rewrite_bound_manifest,
    write_json,
)

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/evaluate_wes_alt2_full_fd.py"


def binding(path):
    return {"path": str(path), "sha256": digest(path)}


def snapshot(path):
    stat = path.stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns, "device": stat.st_dev, "inode": stat.st_ino}


@pytest.fixture
def full_fd(panel, tmp_path):  # noqa: F811 - pytest fixture
    _, _, existing = panel
    windows = json.loads((tmp_path / "native-il-config.json").read_bytes())["windows"]
    calling = tmp_path / "calling.bed"
    scoring = tmp_path / "scoring.bed"
    bed = [f'{w["contig"]}\t{w["start"]-1}\t{w["end"]}\n' for w in windows]
    calling.write_text("".join(bed), encoding="utf-8")
    scoring.write_text("".join(line for w, line in zip(windows, bed, strict=True) if w["start"] != 45),
                       encoding="utf-8")

    truth_path = tmp_path / "truth.vcf.gz"
    with gzip.open(truth_path, "wt") as stream:
        for pos in (10, 20, 25, 30, 50):
            status = "MedConf" if pos == 30 else "PASS;HighConf"
            stream.write(f"chr1\t{pos}\t.\tA\tG\t.\t{status}\t.\n")
    truth_inventory = write_json(tmp_path / "truth-inventory.json", {
        "primary_counts": {"snv": 4},
        "primary_occurrences": [
            {"contig": "chr1", "position": pos, "reference": "A", "alternate": "G", "source_id": "snv"}
            for pos in (10, 20, 25, 50)
        ],
    })
    declaration = write_json(tmp_path / "declaration.json", {
        "protected_execution_permitted": False,
        "calling_bed_sha256": digest(calling), "scoring_bed_sha256": digest(scoring),
        "calling_bases": 7, "scoring_bases": 6,
        "truth_inventory_sha256": digest(truth_inventory), "sources": {"truth_snv": binding(truth_path)},
    })
    old = json.loads((tmp_path / "bundle.json").read_bytes())
    checkpoint = tmp_path / "checkpoint.pt"
    checkpoint.write_bytes(b"frozen checkpoint")
    index = json.loads((tmp_path / "reference-index.json").read_bytes())
    reference = tmp_path / "reference.fa"
    reference.write_text(">chr1\n" + "A" * 60 + "\n", encoding="utf-8")
    fai = Path(f"{reference}.fai")
    fai.write_text("chr1\t60\t6\t60\t61\n", encoding="utf-8")
    bundle_path = write_json(tmp_path / "bundle.json", {**old, "model": binding(checkpoint)})
    index_path = write_json(tmp_path / "reference-index.json", {**index, "sha256": digest(fai)})
    new_bundle_sha = hashlib.sha256(json.dumps(json.loads(bundle_path.read_bytes()), sort_keys=True,
                                              separators=(",", ":")).encode()).hexdigest()

    runtime = {"bundle": binding(bundle_path), "reference_index": binding(index_path),
               "alignment": binding(tmp_path / "cvc-cli-uncapped-c0bc9978"),
               "discovery": binding(tmp_path / "cvc-cli-frozen-34618e9d"),
               "prepare": binding(SCRIPT), "prediction": binding(SCRIPT)}
    read_manifest = tmp_path / "read-manifest.tsv"
    read_manifest.write_text("fixture manifest\n", encoding="utf-8")
    policy_path = tmp_path / "policy.md"
    policy_path.write_text("fixture policy\n", encoding="utf-8")
    head_path = write_json(tmp_path / "head.json", {
        "coef": [0, 0, -2], "mean": [0, 0, 0], "scale": [1, 1, 1], "bias": 0, "threshold": -1,
    })
    prior = {"head": binding(head_path), "runtime": runtime, "manifest": binding(read_manifest),
             "policy": binding(policy_path)}
    prior_path = write_json(tmp_path / "prior.json", prior)
    dna_samples = [{"role": f"{name}_dna", **{kind: str(tmp_path / f"{name}.{kind}") for kind in ("bam", "bai")}}
                   for name in ("tumor", "normal")]
    fd_roles = []
    for sample in dna_samples:
        for kind in ("bam", "bai"):
            p = Path(sample[kind])
            fd_roles.append({"role": sample["role"].removesuffix("_dna"), "data_type": kind,
                             "pair_id": "WES_FD_1", "path": str(p), "stat": snapshot(p),
                             "bytes": str(p.stat().st_size), "md5": hashlib.md5(p.read_bytes()).hexdigest()})
    rna = tmp_path / "rna.cram"
    rna_index = tmp_path / "rna.cram.crai"
    rna.write_bytes(b"fixture CRAM")
    rna_index.write_bytes(b"fixture CRAI")
    rna_sample = {"role": "tumor_rna", "bam": str(rna), "bai": str(rna_index)}
    configs = {}
    for mode in ("dna", "dna_rna"):
        cfg = write_json(tmp_path / f"{mode}-config.json", {
            "windows": windows, "execution": {"max_candidates": 1000000}, "reference": {"fasta": str(reference)},
            "mode": "dna_only" if mode == "dna" else mode,
            "samples": dna_samples if mode == "dna" else [*dna_samples, rna_sample],
        })
        configs[mode] = binding(cfg)
        mode_path = tmp_path / mode
        mode_path.mkdir()
        for kind, name in (("candidates", "candidates"), ("prepared", "features"), ("predictions", "predictions"),
                           ("calls", "calls")):
            shutil.copytree(existing[kind], mode_path / name)
        c, f, p, v = (mode_path / name for name in ("candidates", "features", "predictions", "calls"))
        rewrite_bound_manifest(c / "manifest.json", source_config_sha256=digest(cfg),
                               coverage={"territory": windows})
        cid = json.loads((c / "manifest.json").read_bytes())["identity_sha256"]
        rewrite_bound_manifest(f / "manifest.json", candidate_identity_sha256=cid, bundle_identity_sha256=new_bundle_sha,
                               reference_index={"sha256": digest(fai)})
        fid = json.loads((f / "manifest.json").read_bytes())["identity_sha256"]
        contract = json.loads((p / "contract.json").read_bytes())
        contract["inference_bundle_sha256"] = new_bundle_sha
        for folder in (p, v):
            write_json(folder / "contract.json", contract)
        rewrite_bound_manifest(p / "manifest.json", candidate_identity_sha256=cid, bundle_identity_sha256=new_bundle_sha,
                               prepared_identity_sha256=fid, files={
                                   name: digest(p / name) for name in ("predictions.jsonl", "contract.json")})
        rewrite_bound_manifest(v / "manifest.json", candidate_identity_sha256=cid, files={
            name: digest(v / name) for name in ("somatic.vcf.gz", "contract.json")},
            decision_sha256=hashlib.sha256(json.dumps(contract, sort_keys=True, separators=(",", ":")).encode())
            .hexdigest())
    plan = write_json(tmp_path / "full-fd.json", {
        "schema": "seqc2_fd_alt2_full_transfer_plan.v1", "reference": "GRCh38",
        "calling_bases": 7, "scoring_bases": 6, "configs": configs, **prior, "fd_roles": fd_roles,
        "prior_fd_panel_plan": binding(prior_path), "checkpoint": binding(checkpoint),
        "recall_policy": {"minimum_corrected_alt2_fp_reduction_percent": 20, "lost_highconf_truth": 0},
        "territory": {name: binding(path) for name, path in {
            "calling_bed": calling, "scoring_bed": scoring, "truth_inventory": truth_inventory, "truth_vcf": truth_path,
            "declaration": declaration,
        }.items()},
        "shared_rna": {"bam": {"path": str(rna), **snapshot(rna)}, "index": binding(rna_index)},
    })
    samtools = tmp_path / "samtools"
    samtools.write_text(f"""#!{sys.executable}
import sys
from pathlib import Path
args = sys.argv[1:]
if args[0] == "view":
    Path(args[args.index("-o") + 1]).write_bytes(b"complete slice fixture")
elif args[0] == "mpileup":
    for line in Path(args[args.index("-l") + 1]).read_text().splitlines():
        chrom, start, stop = line.split()
        if args[-1].endswith("/tumor.bam"):
            depth, bases = 2, "GG"
        else:
            depth, bases = 4, "...G" if stop == "40" else "...."
        print(chrom, stop, "A", depth, bases, "I" * depth, sep="\\t")
elif args[0] == "--version-only":
    print("fixture sampler")
else:
    raise SystemExit(2)
""", encoding="utf-8")
    samtools.chmod(0o755)
    out = tmp_path / "full-result"
    argv = [sys.executable, str(SCRIPT), "--plan", str(plan), "--plan-sha256", digest(plan),
            "--run-root", str(tmp_path), "--outdir", str(out), "--samtools", str(samtools)]
    return argv, out


def test_full_fd_reports_native_gate_and_exact_scoring_boundary(full_fd):
    argv, out = full_fd
    completed = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert completed.returncode == 0, completed.stderr
    report = json.loads((out / "report.json").read_bytes())
    assert report["full_territory_pass"] is True
    assert report["production_qualified"] is False
    assert report["truth_denominators"] == {"all": 4, "corrected_alt2": 4, "tumor_unobserved": 0}
    for mode in report["modes"].values():
        assert mode["candidate_missing_truth"] == [["chr1", 25, "A", "G"]]
        assert mode["native_normal"]["all"] == {"fp": 1, "fn": 2, "tp": 2, "indeterminate": 1}
        assert mode["constrained_corrected_alt2_only"]["removed_fp"] == [["chr1", 40, "A", "G"]]
        assert mode["constrained_corrected_alt2_only"]["lost_truth"] == []
    assert report["outputs"]["evidence.tsv"]["rows"] == 6
    assert report["outputs"]["evidence.tsv"]["sha256"] == digest(out / "evidence.tsv")


def test_full_fd_rejects_incomplete_native_territory(full_fd):
    argv, out = full_fd
    p = out.parent / "dna_rna/candidates/manifest.json"
    m = json.loads(p.read_bytes())
    rewrite_bound_manifest(p, coverage={"territory": m["coverage"]["territory"][:-1]})
    completed = subprocess.run(argv, capture_output=True, text=True, check=False)
    assert completed.returncode == 2
    assert "complete calling territory" in completed.stderr
    assert not out.exists()
