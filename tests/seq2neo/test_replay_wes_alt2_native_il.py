"""Exercise the bounded native-IL replay at its on-disk CLI boundary."""

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/replay_wes_alt2_native_il.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


def write_json(path, value):
    path.write_bytes(canonical(value) + b"\n")
    return path


def write_rows(path, rows):
    path.write_bytes(b"".join(canonical(row) + b"\n" for row in rows))
    return path


def manifest(directory, kind, files, **fields):
    doc = {"schema": f"evosomatic.{kind}.v1", "status": "COMPLETE",
           "files": {name: digest(directory / name) for name in files}, **fields}
    doc["identity_sha256"] = hashlib.sha256(canonical(doc)).hexdigest()
    write_json(directory / "manifest.json", doc)
    return doc


@pytest.fixture
def panel(tmp_path):
    root = tmp_path
    dirs = {name: root / name for name in ("candidates", "prepared", "predictions", "calls", "recount")}
    for directory in dirs.values():
        directory.mkdir()

    def allele(pos, alt="G"):
        return ["chr1", pos, "A", alt]

    samples, bindings = [], {}
    for role in ("tumor", "normal"):
        sample = {"sample_id": f"WES_IL_{role}", "role": f"{role}_dna"}
        for kind in ("bam", "bai"):
            path = root / f"{role}.{kind}"
            path.write_text(f"synthetic {kind}")
            samples.append({"pair_id": "WES_IL_1", "role": role, "data_type": kind,
                            "path": str(path), "bytes": str(path.stat().st_size)})
            sample[kind] = str(path)
        bam, bai = Path(sample["bam"]), Path(sample["bai"])
        bindings[sample["role"]] = {"alignment": {"path": str(bam), "size": bam.stat().st_size},
                                    "index": {"path": str(bai), "sha256": digest(bai)},
                                    "sampled_bam_sha256": "e" * 64}

    contract = {"schema": "evosomatic.prediction_contract.v1", "decision_rule": "argmax",
                "class_order": ["Reference", "Germline", "Somatic"], "tie_break": "first_in_class_order",
                "model": {"id": "fixture"}}
    bundle = write_json(root / "bundle.json", {
        "schema": "fixture", "model": {"id": "fixture"}, "prediction_contract": contract,
    })
    pos = (10, 20, 25, 30, 40, 45, 50)
    config = write_json(root / "native-il-config.json", {
        "windows": [{"contig": "chr1", "start": item, "end": item} for item in pos],
        "samples": [{key: str(root / f"{role}.{key}") for key in ("bam", "bai")}
                    | {"role": f"{role}_dna"} for role in ("tumor", "normal")],
    })
    bundle_id = hashlib.sha256(canonical(json.loads(bundle.read_bytes()))).hexdigest()
    ref_fai = write_json(root / "reference-index.json", {"sha256": "c" * 64, "reference_sha256": "d" * 64})
    cvc = root / "cvc-cli-frozen-34618e9d"
    cvc.write_text("discovery binary fixture")
    aligner = root / "cvc-cli-uncapped-c0bc9978"
    aligner.write_text("alignment binary fixture")
    bed = "".join(f"chr1\t{item - 1}\t{item}\n" for item in pos)
    plan = write_json(root / "plan.json", {
        "schema": "wes_alt2_native_il_panel.v1", "reference": "GRCh38",
        "truth": [allele(i) for i in (10, 20, 25, 50)], "other_truth": [allele(30)],
        "challenge": [allele(i) for i in (10, 30, 40, 45)], "coordinates": len(pos),
        "policy": {"corrected_tumor_alt": 2, "minimum_normal_alt": 2, "minimum_normal_depth": 20},
        "inputs": {str(path): digest(path) for path in (config, bundle, ref_fai, cvc, aligner)}, "samples": samples,
    })
    candidates = []
    # At pos 45 the discovered ALT differs from the exact challenge ALT.
    for ordinal, (position, alt) in enumerate(((10, "G"), (20, "G"), (30, "G"), (40, "G"),
                                                (45, "T"), (50, "G"))):
        candidates.append({"occurrence_id": f"occ-{ordinal}", "ordinal": ordinal,
                           "identity": dict(zip(("contig", "position", "ref", "alt"),
                                                allele(position, alt)))})
    cdir = dirs["candidates"]
    crows = write_rows(cdir / "occurrences.jsonl", candidates)
    cmanifest = manifest(cdir, "candidates", [crows.name], count=len(candidates),
                         source_config_sha256=digest(config), producer={"sha256": digest(cvc)},
                         reference={"sha256": "d" * 64})
    fdir = dirs["prepared"]
    prepared = write_rows(fdir / "records.jsonl", [{**row, "status": "SCORED"} for row in candidates])
    fmanifest = manifest(fdir, "prepared", [prepared.name], count=len(candidates), scored=len(candidates),
                         unsupported=0, candidate_identity_sha256=cmanifest["identity_sha256"],
                         bundle_identity_sha256=bundle_id, alignment_producer={"sha256": digest(aligner)},
                         reference_index={"sha256": "c" * 64})
    pdir = dirs["predictions"]
    predictions = write_rows(pdir / "predictions.jsonl", [
        {**row, "status": "SCORED", "class": "Reference" if row["identity"]["position"] == 50 else "Somatic"}
        for row in candidates
    ])
    produced = {**contract, "inference_bundle_sha256": bundle_id}
    pred_contract = write_json(pdir / "contract.json", produced)
    manifest(pdir, "predictions", [predictions.name, pred_contract.name], count=len(candidates), scored=len(candidates), unsupported=0,
             bundle_identity_sha256=bundle_id, candidate_identity_sha256=cmanifest["identity_sha256"],
             prepared_identity_sha256=fmanifest["identity_sha256"], model_batch_size=4)
    vdir = dirs["calls"]
    calls = vdir / "somatic.vcf.gz"
    with gzip.open(calls, "wt") as stream:
        for row in candidates[:-1]:
            key = row["identity"]
            stream.write(f'chr1\t{key["position"]}\t.\tA\t{key["alt"]}\t.\tPASS\t.\n')
    final_contract = write_json(vdir / "contract.json", produced)
    manifest(vdir, "calls", [calls.name, final_contract.name],
             candidate_identity_sha256=cmanifest["identity_sha256"], prediction_sha256=digest(predictions),
             decision_sha256=hashlib.sha256(canonical(produced)).hexdigest())

    rdir = dirs["recount"]
    counts = rdir / "counts.tsv"
    with counts.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("CHROM", "POS", "REF", "ALT", "tumor_depth", "tumor_alt", "normal_depth", "normal_alt"))
        for position in pos:
            for alt in "CGT":
                normal = ("", "") if position == 20 else (21, 2)
                writer.writerow((*allele(position, alt), 30, 2, *normal))
    write_json(rdir / "receipt.json", {"schema": "wes_alt2_native_il_recount.v1", "reference": "GRCh38",
               "plan_sha256": digest(plan), "counts_sha256": digest(counts), "count": 3 * len(pos),
               "bindings": bindings, "review_module_sha256": "f" * 64,
               "implementation_sha256": "b" * 64, "reference_fai_sha256": "c" * 64,
               "panel_bed_sha256": hashlib.sha256(bed.encode()).hexdigest(), "samtools": "fixture",
               "method": "Established Q20/MQ20 BAQ and mate-overlap corrected mpileup, all canonical alternate bases"})
    output = root / "report.json"
    cmd = [sys.executable, str(SCRIPT), "--plan", str(plan), "--plan-sha256", digest(plan),
           "--output", str(output)]
    for name, directory in dirs.items():
        cmd.extend((f"--{name}", str(directory)))
    return cmd, output, dirs


def test_fixed_pair_replay_distinguishes_missing_truth_and_exact_challenge(panel):
    cmd, output, _ = panel
    run = subprocess.run(cmd, capture_output=True, text=True, check=False)
    assert run.returncode == 0, run.stderr
    report = json.loads(output.read_text())
    assert report["truth_denominator"] == 4
    assert report["corrected_alt2_truth_denominator"] == 4
    assert report["corrected_alt2"] == report["all_scoped_calls"]
    assert report["truth"]["not_discovered"] == [["chr1", 25, "A", "G"]]
    assert report["truth"]["baseline_uncalled"] == [["chr1", 50, "A", "G"]]
    assert report["truth"]["lost"] == [["chr1", 10, "A", "G"]]
    assert report["truth"]["retained"] == [["chr1", 20, "A", "G"]]
    assert report["all_scoped_calls"]["baseline"] == {"tp": 2, "fp": 2, "fn": 2, "indeterminate": 1}
    assert report["all_scoped_calls"]["intervention"] == {"tp": 1, "fp": 0, "fn": 3, "indeterminate": 0}
    assert report["exact_ll_challenge"]["baseline"] == {"tp": 1, "fp": 1, "fn": 0, "indeterminate": 1}
    assert report["exact_ll_challenge"]["intervention"] == {"tp": 0, "fp": 0, "fn": 1, "indeterminate": 0}
    assert report["unassessed_calls"] == [["chr1", 20, "A", "G"]]
    assert not report["prespecified_success"]


def rewrite_bound_manifest(path, **updates):
    original = json.loads(path.read_bytes())
    original.pop("identity_sha256")
    original.update(updates)
    original["identity_sha256"] = hashlib.sha256(canonical(original)).hexdigest()
    write_json(path, original)


@pytest.mark.parametrize(("failure", "diagnostic"), [
    ("reorder", "prediction ordered occurrence"),
    ("drop_prediction", "prediction occurrence coverage"),
    ("corrupt_predictions", "predictions artifact checksum"),
    ("drop_recount", "recount must cover"),
    ("impossible_normal", "depth or ALT"),
    ("wrong_role", "BAM or index does not match"),
    ("wrong_recount_method", "recount receipt differs"),
    ("override_final_decision", "frozen Round 4 prediction contract"),
])
def test_invalid_provenance_and_dispositions_do_not_publish(panel, failure, diagnostic):
    cmd, output, dirs = panel
    if failure in {"reorder", "drop_prediction", "corrupt_predictions"}:
        folder = dirs["predictions"]
        p = folder / "predictions.jsonl"
        rows = p.read_bytes().splitlines(keepends=True)
        if failure == "drop_prediction":
            rows.pop()
        else:
            rows[0], rows[1] = rows[1], rows[0]
        p.write_bytes(b"".join(rows))
        if failure != "corrupt_predictions":
            rewrite_bound_manifest(folder / "manifest.json", files={p.name: digest(p),
                                                                    "contract.json": digest(folder / "contract.json")})
            rewrite_bound_manifest(dirs["calls"] / "manifest.json", prediction_sha256=digest(p))
    elif failure == "override_final_decision":
        folder = dirs["calls"]
        path = folder / "contract.json"
        altered = {**json.loads(path.read_bytes()), "decision_override": {"somatic_threshold": 0.95}}
        write_json(path, altered)
        rewrite_bound_manifest(folder / "manifest.json",
                               files={path.name: digest(path), "somatic.vcf.gz": digest(folder / "somatic.vcf.gz")},
                               decision_sha256=hashlib.sha256(canonical(altered)).hexdigest())
    else:
        folder = dirs["recount"]
        p = folder / "counts.tsv"
        receipt = folder / "receipt.json"
        doc = json.loads(receipt.read_bytes())
        if failure == "wrong_role":
            doc["bindings"]["tumor_dna"], doc["bindings"]["normal_dna"] = (
                doc["bindings"]["normal_dna"], doc["bindings"]["tumor_dna"],
            )
        elif failure == "wrong_recount_method":
            doc["method"] = "no overlap correction"
        else:
            rows = p.read_bytes().splitlines(keepends=True)
            if failure == "drop_recount":
                rows.pop()
            else:
                rows[1] = rows[1].replace(b"\t21\t2", b"\t21\t22")
            p.write_bytes(b"".join(rows))
            doc["counts_sha256"] = digest(p)
        write_json(receipt, doc)

    run = subprocess.run(cmd, capture_output=True, text=True, check=False)
    assert run.returncode == 2
    assert diagnostic in run.stderr
    assert not output.exists()


def test_unscored_native_occurrence_may_precede_buffered_inference(panel):
    cmd, output, dirs = panel
    fpath = dirs["prepared"] / "records.jsonl"
    features = [json.loads(row) for row in fpath.read_text().splitlines()]
    # A native publication writes this unsupported row before the pending model batch.
    last = {**features[-1], "status": "UNSUPPORTED", "reason": "fixture"}
    features[-1] = last
    write_rows(fpath, features)
    fdir = dirs["prepared"]
    rewrite_bound_manifest(fdir / "manifest.json", files={fpath.name: digest(fpath)}, unsupported=1, scored=5)
    pdir = dirs["predictions"]
    ppath = pdir / "predictions.jsonl"
    predictions = [json.loads(row) for row in ppath.read_text().splitlines()]
    write_rows(ppath, [*predictions[:4], last, predictions[4]])
    rewrite_bound_manifest(pdir / "manifest.json",
                           files={ppath.name: digest(ppath), "contract.json": digest(pdir / "contract.json")},
                           unsupported=1, scored=5,
                           prepared_identity_sha256=json.loads((fdir / "manifest.json").read_text())["identity_sha256"])
    rewrite_bound_manifest(dirs["calls"] / "manifest.json", prediction_sha256=digest(ppath))
    run = subprocess.run(cmd, capture_output=True, text=True, check=False)
    assert run.returncode == 0, run.stderr
    report = json.loads(output.read_text())
    assert report["native_stages"]["unsupported"] == 1
    assert report["truth"]["baseline_uncalled"] == [["chr1", 50, "A", "G"]]
