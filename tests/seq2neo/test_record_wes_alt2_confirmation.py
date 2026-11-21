import hashlib
import json
import subprocess
import sys
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts/record_wes_alt2_confirmation.py"


def write(path, body):
    path.write_text(json.dumps(body))
    return {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def study(tmp_path, verdict):
    reasons = ["evidence_awaiting_review", "admitted_label_shortfall", "runtime_qualification_blocked"]
    held = verdict == "hold"
    if not held:
        reasons = ["eligible_frozen_comparator_measurements_incomplete"]
    inputs = {
        "handoff": write(tmp_path / "handoff.json", {"schema": "wes_alt2_handoff_receipt.v1",
            "run_class": "pilot", "state": "hold" if held else "feasible",
            "training_approved": False, "reasons": reasons[:2] if held else []}),
        "runtime": write(tmp_path / "runtime.json", {"schema": "wes-alt2-phase3-runtime-v1",
            "status": "blocked" if held else "qualified"}),
    }
    packet = write(tmp_path / "packet.json", {"schema": "wes_alt2_study_packet.v1",
                   "state": "hold" if held else "frozen", "run_class": "pilot", "training_approved": False,
                   "inputs": inputs, "reasons": reasons if held else []})
    return write(tmp_path / "study_report.json", {"schema": "wes_alt2_study_report.v1",
        "run_class": "pilot", "verdict": verdict, "packet": packet, **inputs,
        "confirmation_scoring_approved": False, "reasons": reasons})


def invoke(report, output, *args):
    return subprocess.run([sys.executable, str(SCRIPT), "--study-report", report["path"],
                           "--study-report-sha256", report["sha256"], "--outdir", str(output), *args],
                          text=True, capture_output=True, check=False)


def test_records_actual_hold_without_an_independent_plan(tmp_path):
    report = study(tmp_path, "hold")
    output = tmp_path / "confirmation"
    result = invoke(report, output)
    assert result.returncode == 2, result.stdout + result.stderr
    receipt = json.loads((output / "receipt.json").read_text())
    decision = json.loads((output / "decision.json").read_text())
    assert receipt["schema"] == "wes_alt2_confirmation_receipt.v1"
    assert receipt["state"] == "hold" and receipt["confirmation_scoring_approved"] is False
    assert decision["pilot_verdict"] == "hold"
    assert decision["reasons"] == ["evidence_awaiting_review", "admitted_label_shortfall",
                                   "runtime_qualification_blocked"]
    assert decision["HCC1395_WES"] == "development"
    assert "protocol.json" not in receipt["outputs"]
    assert not (output / "protocol.json").exists()
    for name, record in receipt["outputs"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == record["sha256"]


def test_inconclusive_receipt_has_no_protocol_and_requires_unchanged_inputs(tmp_path):
    report = study(tmp_path, "inconclusive")
    out = tmp_path / "inconclusive"
    run = invoke(report, out)
    assert run.returncode == 2, run.stdout + run.stderr
    assert json.loads((out / "receipt.json").read_text())["state"] == "inconclusive"
    assert json.loads((out / "decision.json").read_text())["reasons"] == [
        "eligible_frozen_comparator_measurements_incomplete"]
    assert not (out / "protocol.json").exists()
    (tmp_path / "runtime.json").write_text("{}")
    rejected = tmp_path / "changed"
    run = invoke(report, rejected)
    assert run.returncode == 1 and "SHA-256 mismatch" in run.stderr
    assert not rejected.exists()


def test_scale_freezes_a_disjoint_panel_with_locked_operating_point(tmp_path):
    hex64 = "9" * 64
    identities = {"donors": ["pilot-donor"], "cell_lines": [], "replicate_groups": ["pilot-rep"]}
    pilot_identity = write(tmp_path / "pilot_identity.json", dict(identities,
        schema="candidate_vcf.wes_alt2_biological_identity.v1", cohort_id="pilot",
        protocol_sha256=hex64))
    development_identity = write(tmp_path / "dev_identity.json", {
        "schema": "candidate_vcf.wes_alt2_biological_identity.v1", "cohort_id": "development",
        "protocol_sha256": hex64, "donors": [], "cell_lines": ["HCC1395"],
        "replicate_groups": ["development-rep"]})
    modalities = ("dna", "dna-rna")
    rules = {modality: {"min_alt2_qual": 20.0,
                        "kind": "min_final_vcf_qual_at_exactly_two_tumor_dna_alt_records"}
             for modality in modalities}
    fit = write(tmp_path / "fit.json", {"schema": "candidate_vcf.wes_alt2_fit.v2",
        "cohort_id": "development", "frame": {"protocol": {"sha256": hex64}},
        "inputs": {"biological_identity": development_identity}, "selected_rules": rules})
    reference = {}
    for name, value in (("reference", ">chr2\n" + "A" * 450 + "\n"),
                        ("reference_fai", "chr2\t450\t6\t450\t451\n")):
        path = tmp_path / name
        path.write_text(value)
        reference[name] = {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    fasta = Path(reference["reference"]["path"])
    stat = fasta.stat()
    metadata_only = {"path": str(fasta), "size": stat.st_size, "inode": stat.st_ino,
                     "mtime_ns": stat.st_mtime_ns, "resolved": str(fasta.resolve())}
    lock = write(tmp_path / "scoring_lock.json", {"schema": "candidate_vcf.wes_alt2_lock.v2",
        "cohort_id": "pilot", "frame": {"protocol": {"sha256": hex64},
                                        **(reference | {"reference": metadata_only})},
        "fit": fit, "biological_identity": pilot_identity,
        "rule": {"evidence_method": "model-independent ALT2 strand-filtered tumor DNA"}})
    handoff = write(tmp_path / "handoff.json", {"schema": "wes_alt2_handoff_receipt.v1",
        "run_class": "pilot", "training_approved": False, "state": "feasible", "reasons": []})
    runtime = write(tmp_path / "runtime.json", {"schema": "wes-alt2-phase3-runtime-v1", "status": "qualified"})
    packet = write(tmp_path / "packet.json", {"schema": "wes_alt2_study_packet.v1", "run_class": "pilot",
        "training_approved": False, "state": "frozen", "inputs": {"scoring_lock": lock,
        "handoff": handoff, "runtime": runtime}})
    treatment = "negatives_and_positives"
    winner = {"primary_pass": True, "scaling": "pass"}
    scores = {"schema": "candidate_vcf.wes_alt2_report.v1", "lock": lock, "scaling": "pass",
              "treatments": {treatment: dict(winner, modalities=dict.fromkeys(modalities, winner))}}
    scoring_hash = write(tmp_path / "scoring.json", scores)["sha256"]
    model = write(tmp_path / "model.json", {"schema": "candidate_vcf.wes_alt2_model_contract.v1",
        "checkpoint_sha256": hex64, "output_policy_sha256": hex64,
        "prediction_policy": {"decision_rule": "main_argmax_raw_logits_v1", "tie_break": "lowest_index"}})
    report = write(tmp_path / "study_report.json", {"schema": "wes_alt2_study_report.v1",
        "run_class": "pilot", "verdict": "scale", "packet": packet, "handoff": handoff,
        "runtime": runtime, "confirmation_scoring_approved": False, "reasons": [],
        "passing_arms": [treatment], "scoring": scores, "scoring_artifacts": {"scoring.json": scoring_hash},
        "evaluation_provenance": {
            f"{arm}/{modality}": {"model_contract": model}
            for arm in (treatment, "anchors_only") for modality in modalities
        } | {"frozen_model": {"model_contract": model}}})
    nothing = {"sample_ids": [], "donors": [], "cell_lines": [], "replicate_groups": []}
    exclusions = write(tmp_path / "identities.json", {"schema": "wes_alt2_confirmation_exclusions.v1",
        "groups": {"training": dict(nothing, donors=["train-donor"]),
                   "development": dict(nothing, cell_lines=["HCC1395"]),
                   "pilot": dict(nothing, donors=["pilot-donor"]),
                   "external_exploratory": dict(nothing, donors=["external-donor"])}})
    bed = tmp_path / "callable.bed"
    bed.write_text("chr2\t0\t400\n")
    truth = tmp_path / "truth.vcf"
    truth.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     + "".join(f"chr2\t{pos}\t.\tA\tC\t.\tPASS\tVAF={.03 if pos <= 25 else .1}\n"
                               for pos in range(1, 101))
                     + "".join(f"chr2\t{pos}\t.\tA\tAT\t.\tPASS\t.\n"
                               for pos in range(101, 111)))
    alt_counts = tmp_path / "alt_counts.csv"
    alt_counts.write_text("CHROM,POS,REF,ALT,tumor_dna_alt_count\n"
                          + "".join(f"chr2,{pos},A,C,{2 if pos <= 40 else 3}\n"
                                    for pos in range(1, 101)))

    def denominator_bindings(sample_id, *, alt2=40, method="model-independent ALT2 strand-filtered tumor DNA"):
        evidence = write(tmp_path / f"evidence-{sample_id}.json", {
            "schema": "candidate_vcf.wes_alt2_evidence.v1", "model_independent": True, "method": method,
            "tumor_sample": sample_id, "tumor_alignment": "/declared/input.bam",
            "reference_fai_sha256": reference["reference_fai"]["sha256"], "counts": alt_counts.name,
            "counts_sha256": hashlib.sha256(alt_counts.read_bytes()).hexdigest(),
        })
        artifacts = {"alt2_evidence": evidence, **{
            name: {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
            for name, path in (("callable_bed", bed), ("truth_vcf", truth))}}
        counts = {"ALT2": alt2, "SNV": 100, "INDEL": 10, "low_vaf_snv": 25}
        denom = write(tmp_path / f"denominators-{sample_id}-{alt2}.json", {
            "schema": "wes_alt2_confirmation_denominators.v1", "sample_id": sample_id,
            "reference_build": "GRCh38", "inputs": {
                key: value["sha256"] for key, value in (artifacts | reference).items()},
            "callable_bases": 400, "eligible_truth": dict.fromkeys(modalities, counts),
            "model_independent": True, "membership_fixed_before_normalization": True,
        })
        return artifacts | {"denominators": denom}

    panel = {"schema": "wes_alt2_confirmation_panel.v1", "cohort_id": "confirmation",
        "reference_build": "GRCh38", "treatment": treatment, "exclusion_registry": exclusions,
        "subjects": [{"sample_id": "S-INDEPENDENT", "donor": "new-donor", "cell_line": None,
                      "replicate_group": "new-rep", "role": "confirmation",
                      "assay": {"name": "WES", "capture": "declared panel", "platform": "declared platform",
                                "rna_protocol": "declared RNA-seq"},
                      **denominator_bindings("S-INDEPENDENT")}],
        "recall_margin": {"ALT2": 0.02, "SNV": 0.015, "rationale": "Declared before scoring"},
        "protected_strata": {"INDEL": "all eligible indels", "low_vaf_snv": "truth VAF below 5%"},
        "low_vaf_snv_policy": {"info_field": "VAF", "upper_exclusive": 0.05},
        "uncertainty": {"confidence": 0.95, "replicates": 2000, "seed": 42},
        "power_limits": "Single independently declared subject. Subject uncertainty remains unresolved.",
    }
    panel_path = write(tmp_path / "panel.json", panel)
    out = tmp_path / "locked"
    run = invoke(report, out, "--panel", panel_path["path"], "--panel-sha256", panel_path["sha256"])
    assert run.returncode == 0, run.stdout + run.stderr
    receipt = json.loads((out / "receipt.json").read_text())
    protocol = json.loads((out / "protocol.json").read_text())
    assert receipt["state"] == "protocol_locked" and receipt["confirmation_scoring_approved"] is False
    assert protocol["treatment"] == treatment
    assert protocol["operating_point"]["frozen_comparator"]["rules"] == rules
    assert protocol["eligible_truth"]["dna"]["ALT2"] == 40
    assert protocol["recall_margin_resolution"]["dna"]["ALT2"]["max_net_lost_truth_alleles"] == 0
    assert protocol["recall_margin_resolution"]["dna"]["SNV"]["one_truth_allele"] == 0.01
    assert protocol["uncertainty"]["independent_clusters"] == 1
    assert protocol["subjects"][0]["role"] == "confirmation"
    assert protocol["reference"]["reference"]["sha256"] == reference["reference"]["sha256"]

    first = panel["subjects"][0]
    first["cell_line"] = "NEW-LINE"
    panel["subjects"].append(first | {"sample_id": "S-REPLICATE", "donor": None,
        "replicate_group": "alternate-assay-group", "assay": {"name": "WES", "capture": "second assay"},
        **denominator_bindings("S-REPLICATE")})
    panel_path = write(tmp_path / "replicate.json", panel)
    replicate = tmp_path / "replicate"
    run = invoke(report, replicate, "--panel", panel_path["path"], "--panel-sha256", panel_path["sha256"])
    assert run.returncode == 0, run.stderr
    frozen = json.loads((replicate / "protocol.json").read_text())
    assert frozen["uncertainty"]["independent_clusters"] == 1
    assert frozen["eligible_truth"]["dna"]["ALT2"] == 80

    panel["subjects"].pop()
    first.update(denominator_bindings("S-INDEPENDENT", alt2=41))
    panel_path = write(tmp_path / "false-count.json", panel)
    rejected = tmp_path / "false-count"
    run = invoke(report, rejected, "--panel", panel_path["path"], "--panel-sha256", panel_path["sha256"])
    assert run.returncode == 1 and "eligible truth counts differ" in run.stderr
    assert not rejected.exists()

    first.update(denominator_bindings("S-INDEPENDENT", method="different method"))
    panel_path = write(tmp_path / "false-method.json", panel)
    rejected = tmp_path / "false-method"
    run = invoke(report, rejected, "--panel", panel_path["path"], "--panel-sha256", panel_path["sha256"])
    assert run.returncode == 1 and "method differs" in run.stderr
    assert not rejected.exists()

    first.update(denominator_bindings("S-INDEPENDENT"))
    panel["subjects"][0]["donor"] = "PILOT-DONOR"
    panel_path = write(tmp_path / "overlap.json", panel)
    rejected = tmp_path / "rejected"
    run = invoke(report, rejected, "--panel", panel_path["path"], "--panel-sha256", panel_path["sha256"])
    assert run.returncode == 1 and "overlap" in run.stderr
    assert not rejected.exists()
