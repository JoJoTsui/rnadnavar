"""Export original primary records and a separate, unlabeled two-donor review queue."""

import argparse
import csv
import gzip
import importlib.util
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pysam
from gc_columns import SELECTOR, labels
from gc_inputs import ROSTER
from gc_labels import SAMPLES, audit
from gc_panel import REFERENCE
from gc_recount import evidence
from selection import (
    CHROMS,
    ROOT,
    checked_copy,
    digest,
    encode,
    read_checked,
    require,
    write,
)

TRAIN = {f"chr{c}" for c in CHROMS["train"]}


def primary_status(vcf, sites):
    result = {}
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alts, _, label, _ = line.split("\t", 7)
            for alt in alts.split(","):
                key = chrom, int(pos), ref, alt
                if key in sites:
                    require(key not in result, "duplicate primary source")
                    result[key] = (
                        "no_consensus" if label == "NoConsensus" else "primary_veto"
                    )
    return result


def measure(site, bams, gate):
    chrom, pos, ref, alt = site
    if not (len(ref) == len(alt) == 1 and set(ref + alt) <= set("ACGT")):
        return {"reason": "requires_haplotype_review"}
    if chrom not in TRAIN:
        return {"reason": "outside_training_chromosomes"}
    paired = {
        role: gate.templates(bam.fetch(chrom, pos - 1, pos), site)
        for role, bam in bams.items()
    }
    paired["reason"] = gate.decision(site, paired["normal"], paired["tumor"], None)
    return paired


def export(sample, args, selector, gate, report, review, identity, inputs):
    src = args.replay
    require(audit(sample, src) == report["supplement"][sample], "changed G7 audit")
    main = src / "main" / f"{sample}.review.vcf.gz"
    dispute = src / f"{sample}.unresolved.tsv"
    for p in (main, Path(str(main) + ".tbi"), dispute):
        checked_copy(p, args.out / p.name, digest(p))
    with dispute.open() as f:
        unresolved = {
            (r["chrom"], int(r["pos"]), r["ref"], r["alt"])
            for r in csv.DictReader(f, delimiter="\t")
        }
    paths = [
        src / "tumor" / f"{sample}.{c}.vcf.gz"
        for c in ("mutect2", "deepsomatic", "strelka")
    ]
    calls = selector.load_callers(paths)
    replay = selector.select(sample, selector.load_main(main), calls, 8494, 8494)
    sampled = labels(src / "sampled" / f"{sample}.supplement.vcf.gz")
    require(set(replay["sampled"]) == sampled, "sampling drift")
    qc = evidence(src / "qc" / f"{sample}.tumor_dna.tsv.gz")
    final = labels(src / "g7" / f"{sample}.labels.vcf.gz")
    raw = review["samples"][sample]["stages"]["rescue"]
    require(digest(Path(raw["final"])) == raw["sha256"], "changed review source")
    status = primary_status(raw["final"], {key for key, _ in sampled})
    summary = {
        k: Counter()
        for k in (
            "stage",
            "primary",
            "caller",
            "g7_recount",
            "rna_dispute",
            "g7_normal_alt",
        )
    }
    paths = {
        role: Path(inputs[key])
        for role, key in (("normal", "bam_dn"), ("tumor", "bam_dt"))
    }
    for role, p in paths.items():
        require(
            digest(p) == identity["files"][sample]["sources"][role],
            "changed DNA alignment",
        )
    with (
        pysam.AlignmentFile(paths["normal"], require_index=True) as normal,
        pysam.AlignmentFile(paths["tumor"], require_index=True) as tumor,
        gzip.GzipFile(
            filename=str(args.out / f"{sample}.audit.jsonl.gz"), mode="xb", mtime=0
        ) as dst,
    ):
        for key, old_label in sorted(sampled):
            caller, alt, depth = calls[key]
            counts = qc.get((key, old_label))
            step = (
                "zero_normal_g3"
                if counts is None
                else "g7_excluded"
                if (key, old_label) not in final
                else "g7_retained"
            )
            row = {
                "site": key,
                "sample": sample,
                "primary": status.get(key, "absent"),
                "stage": step,
                "rna_dispute": key in unresolved,
                "caller": caller or "unresolved",
                "max_tumor_alt": alt,
                "caller_dp": depth,
                "alt_bin": selector.alt_bin(alt),
                "g7": dict(
                    zip(
                        ("alt_fragments", "ref_fragments", "alt_reads", "ref_reads"),
                        counts,
                        strict=True,
                    )
                )
                if counts
                else None,
            }
            for field in ("stage", "primary", "caller", "rna_dispute"):
                summary[field][str(row[field])] += 1
            if step == "g7_excluded":
                check = measure(key, {"normal": normal, "tumor": tumor}, gate)
                row["recount"] = check
                summary["g7_recount"][check["reason"]] += 1
                if "normal" in check:
                    summary["g7_normal_alt"][
                        "observed" if check["normal"]["alt"] else "none_observed"
                    ] += 1
            dst.write((json.dumps(row, sort_keys=True) + "\n").encode())
    return summary


def run(args):
    sys.path.insert(0, str(ROOT / "bin"))
    import build_v4_hard_negatives as gate

    read_checked(args.replay / "SHA256SUMS", args.pin)
    subprocess.run(
        ["sha256sum", "--strict", "--quiet", "-c", "SHA256SUMS"],
        cwd=args.replay,
        check=True,
    )
    report = json.loads((args.replay / "candidates.json").read_bytes())
    handoff = json.loads(read_checked(args.source / "handoff.json", report["handoff"]))
    identity = json.loads(read_checked(args.identity, handoff["identity"]))
    review = json.loads(
        read_checked(args.source / "review/review.json", report["review"])
    )
    inputs = list(
        csv.DictReader(
            read_checked(args.source / "inputs.tsv", handoff["inputs"])
            .decode()
            .splitlines(),
            delimiter="\t",
        )
    )
    require(
        [r["sample_id"] for r in inputs] == list(SAMPLES)
        and report["reference"] == REFERENCE
        and handoff["roster"] == ROSTER
        and identity["passed"] is True
        and identity["scope"] == "matched_triplet"
        and report["fit_allowed"] is False
        and report["training_inputs"] == []
        and review["training_approved"] is False,
        "not a verified pilot replay",
    )
    read_checked(args.selector, SELECTOR)
    spec = importlib.util.spec_from_file_location("gc_selector", args.selector)
    selector = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(selector)
    args.out.mkdir()
    samples = {}
    for row in inputs:
        sample = row["sample_id"]
        samples[sample] = export(
            sample, args, selector, gate, report, review, identity, row
        )
        print(sample, json.dumps(samples[sample], sort_keys=True), flush=True)
    manifest = {
        "schema": "gc.unlabeled_review.2",
        "build": "GRCh38",
        "reference": REFERENCE,
        "roster": ROSTER,
        "source_inventory": args.pin,
        "handoff": report["handoff"],
        "identity": handoff["identity"],
        "selector": SELECTOR,
        "fit_allowed": False,
        "training_inputs": [],
        "independent_negatives": 0,
        "primary": "*.review.vcf.gz",
        "disputed": "*.unresolved.tsv",
        "unlabeled": "*.audit.jsonl.gz",
        "uncertainty": [
            "workflow_derived_primary",
            "no_orthogonal_adjudication",
            "template_identity_approximate",
            "non_snv_support_unresolved",
        ],
        "recount": {
            "scope": "g7_excluded_snv_chr2_20",
            "min_mq": gate.evidence.SETTINGS["min_mq"],
            "min_bq": gate.evidence.SETTINGS["min_bq"],
            "min_depth": gate.MIN_DEPTH,
            "counter_sha256": digest(Path(gate.__file__)),
            "observation_sha256": digest(Path(gate.evidence.__file__)),
        },
        "samples": samples,
    }
    write(args.out / "manifest.json", encode(manifest))
    files = "".join(f"{digest(p)}  {p.name}\n" for p in sorted(args.out.iterdir()))
    print(write(args.out / "SHA256SUMS", files.encode()), flush=True)
    subprocess.run(
        ["sha256sum", "--strict", "--quiet", "-c", "SHA256SUMS"],
        cwd=args.out,
        check=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("replay", "source", "identity", "selector", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--pin", required=True)
    run(parser.parse_args())
