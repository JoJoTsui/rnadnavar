#!/usr/bin/env python3
"""Replay a fixed single-normal rule on the native IL SEQC2 development panel."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import tempfile
from itertools import zip_longest
from pathlib import Path

from replay_wes_alt2_normal_coverage import canonical_key, read_bound

BASES = "ACGT"
CLASSES = {"Reference", "Germline", "Somatic"}
KEY_COLUMNS = ("CHROM", "POS", "REF", "ALT")
DISCOVERY = "cvc-cli-frozen-34618e9d"
ALIGNMENT = "cvc-cli-uncapped-c0bc9978"
RECOUNT_METHOD = "Established Q20/MQ20 BAQ and mate-overlap corrected mpileup, all canonical alternate bases"
PREDICTION_PROVENANCE = {"inference_bundle_sha256", "consumer_source_sha256",
                         "calling_implementation_sha256", "inference_report_sha256"}
POLICY = {"corrected_tumor_alt": 2, "minimum_normal_alt": 2, "minimum_normal_depth": 20}


def json_digest(document):
    return hashlib.sha256(json.dumps(
        document, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False,
    ).encode("utf-8")).hexdigest()


def sha256(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        while block := stream.read(1024 * 1024):
            digest.update(block)
        return digest.hexdigest()


def manifest(directory, kind, *required_files):
    path = directory / "manifest.json"
    data, binding = read_bound(path)
    document = json.loads(data)
    body = {key: value for key, value in document.items() if key != "identity_sha256"}
    if (document["schema"] != f"evosomatic.{kind}.v1" or document["status"] != "COMPLETE"
            or document["identity_sha256"] != json_digest(body)
            or set(required_files) - document["files"].keys()):
        raise ValueError(f"{kind} stage is incomplete or has an invalid manifest identity")
    for name, expected in document["files"].items():
        if not name or Path(name).name != name or sha256(directory / name) != expected:
            raise ValueError(f"{kind} artifact checksum or path mismatch for {name}")
    return document, binding


def exact_sites(rows):
    result = set()
    for chrom, pos, ref, alt in rows:
        if type(pos) is not int:
            raise ValueError("frozen or native alleles require integer positions")
        key = canonical_key(chrom, pos, ref, alt)
        if key in result:
            raise ValueError(f"duplicate frozen allele {key}")
        result.add(key)
    return result


def frozen_plan(path, expected):
    data, binding = read_bound(path, {"sha256": expected})
    plan = json.loads(data)
    if (plan["schema"] != "wes_alt2_native_il_panel.v1" or plan["reference"] != "GRCh38"
            or plan["policy"] != POLICY):
        raise ValueError("expected the frozen GRCh38 native IL panel and single-normal rule")
    truth, other, challenge = (exact_sites(plan[key]) for key in ("truth", "other_truth", "challenge"))
    if not truth or not challenge or truth & other:
        raise ValueError("invalid or contradictory frozen truth/challenge tiers")
    loci = {}
    for chrom, pos, ref, _ in truth | challenge:
        if loci.setdefault((chrom, pos), ref) != ref:
            raise ValueError(f"conflicting reference at {chrom}:{pos}")
    if len(loci) != plan["coordinates"]:
        raise ValueError("frozen coordinate count mismatch")
    sources = {}
    for name, digest in plan["inputs"].items():
        input_path = Path(name)
        if not input_path.is_absolute() or sha256(input_path) != digest:
            raise ValueError(f"frozen input checksum mismatch for {name}")
        if input_path.name in {"native-il-config.json", "bundle.json", "reference-index.json", DISCOVERY, ALIGNMENT}:
            if input_path.name in sources:
                raise ValueError(f"multiple frozen inputs named {input_path.name}")
            sources[input_path.name] = input_path, digest
    config_path, config_sha = sources["native-il-config.json"]
    config = json.loads(config_path.read_bytes())
    windows = [(row["contig"], row["start"], row["end"]) for row in config["windows"]]
    if set(windows) != {(chrom, pos, pos) for chrom, pos in loci} or len(windows) != len(loci):
        raise ValueError("native configuration differs from the frozen coordinate panel")
    bundle_path, _ = sources["bundle.json"]
    index_path, _ = sources["reference-index.json"]
    index = json.loads(index_path.read_bytes())
    bundle = json.loads(bundle_path.read_bytes())
    source_hashes = {
        "config": config_sha, "bundle": json_digest(bundle), "reference": index["reference_sha256"],
        "fai": index["sha256"], "discovery": sources[DISCOVERY][1], "alignment": sources[ALIGNMENT][1],
    }
    return plan, binding, truth, other, challenge, loci, config, source_hashes, bundle["prediction_contract"]


def jsonl(path):
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            yield json.loads(line)


def snv_identity(identity, loci):
    chrom, pos, ref, alt = (identity[name] for name in ("contig", "position", "ref", "alt"))
    if type(pos) is not int or pos < 1:
        raise ValueError("invalid native allele position")
    if len(ref) != 1 or len(alt) != 1:
        return None
    key = canonical_key(chrom, pos, ref, alt)
    if loci.get((chrom, pos)) != ref:
        raise ValueError(f"native SNV lies outside the frozen coordinate/reference scope: {key}")
    return key


def ordered_dispositions(candidates, records, loci, width, discovered, candidate_count, *, allele_key=snv_identity):
    seen, scored = set(), []
    count = 0
    for candidate, prepared in zip_longest(candidates, records):
        if candidate is None or prepared is None:
            raise ValueError("candidate and prepared occurrence counts differ")
        oid, identity, ordinal = (candidate[key] for key in ("occurrence_id", "identity", "ordinal"))
        if (not isinstance(oid, str) or not oid or oid in seen
                or ordinal != count or (oid, identity, ordinal) != tuple(
                    prepared[key] for key in ("occurrence_id", "identity", "ordinal")
                )):
            raise ValueError("candidate and prepared ordered occurrence identities differ")
        count += 1
        seen.add(oid)
        key = allele_key(identity, loci)
        if key is not None:
            discovered.add(key)
        status = prepared["status"]
        if status == "SCORED":
            scored.append((oid, identity, status, key))
            if len(scored) == width:
                yield from scored
                scored.clear()
        elif status == "UNSUPPORTED":
            # Native predict writes unsupported records immediately, before any pending model batch.
            yield oid, identity, status, key
        else:
            raise ValueError(f"invalid prepared disposition {status}")
    if count != candidate_count:
        raise ValueError("incomplete candidate stream")
    yield from scored


def called_snvs(path, loci, somatic, *, allele_key=snv_identity):
    result = set()
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, status, *_ = line.rstrip("\n").split("\t")
            if status != "PASS":
                continue
            allele = allele_key(
                {"contig": chrom, "position": int(pos), "ref": ref, "alt": alt}, loci,
            )
            if allele is not None:
                if allele in result or allele not in somatic:
                    raise ValueError("published PASS call is duplicate or lacks matching native Somatic prediction")
                result.add(allele)
    return result


def native_outputs(args, loci, source_hashes, frozen_contract, *, allele_key=snv_identity, max_occurrences=12000):
    cmanifest, cbind = manifest(args.candidates, "candidates", "occurrences.jsonl")
    prepared, fbind = manifest(args.prepared, "prepared", "records.jsonl")
    predictions, pbind = manifest(args.predictions, "predictions", "predictions.jsonl", "contract.json")
    calls, vbind = manifest(args.calls, "calls", "somatic.vcf.gz", "contract.json")
    count, cid = cmanifest["count"], cmanifest["identity_sha256"]
    width = predictions["model_batch_size"]
    if (cmanifest["source_config_sha256"] != source_hashes["config"]
            or cmanifest["producer"]["sha256"] != source_hashes["discovery"]
            or cmanifest["reference"]["sha256"] != source_hashes["reference"]
            or prepared["alignment_producer"]["sha256"] != source_hashes["alignment"]
            or prepared["reference_index"]["sha256"] != source_hashes["fai"]
            or any(doc["candidate_identity_sha256"] != cid for doc in (prepared, predictions, calls))
            or any(doc["bundle_identity_sha256"] != source_hashes["bundle"] for doc in (prepared, predictions))
            or predictions["prepared_identity_sha256"] != prepared["identity_sha256"]
            or calls["prediction_sha256"] != predictions["files"]["predictions.jsonl"]
            or type(count) is not int or not 0 <= count <= max_occurrences or type(width) is not int or not 1 <= width <= 12000
            or any(type(doc["count"]) is not int or doc["count"] != count for doc in (predictions, prepared))):
        raise ValueError("native stage identities do not bind the same panel, checkpoint and prediction stream")
    prediction_contract = json.loads((args.predictions / "contract.json").read_bytes())
    final_contract = json.loads((args.calls / "contract.json").read_bytes())
    if (prediction_contract["inference_bundle_sha256"] != source_hashes["bundle"]
            or {name: value for name, value in prediction_contract.items() if name not in PREDICTION_PROVENANCE}
            != frozen_contract
            or frozen_contract["decision_rule"] != "argmax"
            or frozen_contract["tie_break"] != "first_in_class_order"
            or {"decision_override", "somatic_threshold"} & frozen_contract.keys()
            or final_contract != prediction_contract
            or calls["decision_sha256"] != json_digest(final_contract)):
        raise ValueError("publisher decisions differ from the frozen Round 4 prediction contract")
    discovered, somatic = set(), set()
    ordered = ordered_dispositions(
        jsonl(args.candidates / "occurrences.jsonl"), jsonl(args.prepared / "records.jsonl"),
        loci, width, discovered, count, allele_key=allele_key,
    )
    scored = unsupported = 0
    for expected, row in zip_longest(ordered, jsonl(args.predictions / "predictions.jsonl")):
        if expected is None or row is None:
            raise ValueError("prediction occurrence coverage is incomplete")
        oid, identity, status, key = expected
        if (row["occurrence_id"], row["identity"], row["status"]) != (oid, identity, status):
            raise ValueError("prediction ordered occurrence identity or status mismatch")
        if status == "SCORED":
            label = row["class"]
            if label not in CLASSES:
                raise ValueError(f"invalid native class {label}")
            scored += 1
            if key is not None and label == "Somatic":
                somatic.add(key)
        else:
            unsupported += 1
            if "class" in row:
                raise ValueError("unsupported occurrence has a class")
    if any((doc["scored"], doc["unsupported"]) != (scored, unsupported) for doc in (prepared, predictions)):
        raise ValueError("native stage disposition totals disagree with observed stream")
    baseline = called_snvs(args.calls / "somatic.vcf.gz", loci, somatic, allele_key=allele_key)
    return baseline, discovered, {"candidates": cbind, "prepared": fbind, "predictions": pbind, "calls": vbind}, {
        "occurrences": count, "scored": scored, "unsupported": unsupported,
        "discovered_exact_snv": len(discovered), "predicted_somatic_exact_snv": len(somatic),
        "published_pass_exact_snv": len(baseline),
    }


def observation(depth, alt):
    if depth == alt == "":
        return None
    depth, alt = int(depth), int(alt)
    if not 0 <= alt <= depth:
        raise ValueError("invalid native recount depth or ALT")
    return depth, alt


def recount(path, plan, plan_sha, config, loci, fai_sha):
    receipt_raw, rbind = read_bound(path / "receipt.json")
    receipt = json.loads(receipt_raw)
    bed = "".join(f"{chrom}\t{pos - 1}\t{pos}\n" for chrom, pos in sorted(loci))
    roles = {"tumor_dna", "normal_dna"}
    if (receipt["schema"] != "wes_alt2_native_il_recount.v1" or receipt["plan_sha256"] != plan_sha
            or receipt["reference"] != plan["reference"] or set(receipt["bindings"]) != roles
            or receipt["reference_fai_sha256"] != fai_sha or receipt["method"] != RECOUNT_METHOD
            or receipt["panel_bed_sha256"] != hashlib.sha256(bed.encode("utf-8")).hexdigest()):
        raise ValueError("recount receipt differs from the frozen panel or native DNA protocol")
    expected_samples = {(row["role"], row["data_type"]): row for row in plan["samples"]}
    if (len(expected_samples) != 4 or len(plan["samples"]) != 4 or len(config["samples"]) != 2
            or {sample["role"] for sample in config["samples"]} != roles
            or {row["pair_id"] for row in plan["samples"]} != {"WES_IL_1"}):
        raise ValueError("native IL requires one bound tumor/normal BAM and index each")
    for sample in config["samples"]:
        role = sample["role"]
        binding = receipt["bindings"][role]
        alignment, index = binding["alignment"], binding["index"]
        ba, bi = Path(sample["bam"]), Path(sample["bai"])
        source_bam = expected_samples[role.removesuffix("_dna"), "bam"]
        source_index = expected_samples[role.removesuffix("_dna"), "bai"]
        if (ba.resolve() != Path(source_bam["path"]).resolve()
                or bi.resolve() != Path(source_index["path"]).resolve()
                or Path(alignment["path"]).resolve() != ba.resolve()
                or Path(index["path"]).resolve() != bi.resolve()
                or ba.stat().st_size != alignment["size"] or alignment["size"] != int(source_bam["bytes"])
                or bi.stat().st_size != int(source_index["bytes"]) or sha256(bi) != index["sha256"]
                or (alignment.get("mtime_ns") is not None and ba.stat().st_mtime_ns != alignment["mtime_ns"])
                or not re.fullmatch(r"[a-f0-9]{64}", binding["sampled_bam_sha256"])):
            raise ValueError(f"recount {role} BAM or index does not match frozen native inputs")
    for key in ("review_module_sha256", "implementation_sha256", "reference_fai_sha256", "panel_bed_sha256"):
        if not re.fullmatch(r"[a-f0-9]{64}", receipt[key]):
            raise ValueError(f"missing or invalid recount provenance for {key}")
    data, tbind = read_bound(path / "counts.tsv", {"sha256": receipt["counts_sha256"]})
    rows = csv.DictReader(io.StringIO(data.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if rows.fieldnames != [*KEY_COLUMNS, "tumor_depth", "tumor_alt", "normal_depth", "normal_alt"]:
        raise ValueError("native recount columns differ from the frozen exact allele contract")
    counts = {}
    for row in rows:
        key = canonical_key(*(row[col] for col in KEY_COLUMNS))
        if key in counts or None in row or None in row.values():
            raise ValueError("duplicate or malformed native recount row")
        counts[key] = (observation(row["tumor_depth"], row["tumor_alt"]),
                       observation(row["normal_depth"], row["normal_alt"]))
    expected = {(chrom, pos, ref, alt) for (chrom, pos), ref in loci.items() for alt in BASES if alt != ref}
    if counts.keys() != expected or receipt["count"] != len(expected):
        raise ValueError("native recount must cover every canonical SNV at the frozen coordinates")
    return counts, {"table": tbind, "receipt": rbind, "provenance": receipt}


def confusion(calls, truth, other):
    return {"tp": len(calls & truth), "fp": len(calls - truth - other),
            "fn": len(truth - calls), "indeterminate": len(calls & other)}


def comparison(scope_truth, baseline, treated, other):
    return {"baseline": confusion(baseline, scope_truth, other),
            "intervention": confusion(treated, scope_truth, other)}


def replay(args):
    plan, plan_binding, truth, other, challenge, loci, config, source_hashes, frozen_contract = frozen_plan(
        args.plan, args.plan_sha256,
    )
    baseline, discovered, stage_bindings, stage_counts = native_outputs(args, loci, source_hashes, frozen_contract)
    counts, recount_binding = recount(args.recount, plan, plan_binding["sha256"], config, loci, source_hashes["fai"])
    alt2 = {key for key, (tumor, _) in counts.items() if tumor is not None and tumor[1] == POLICY["corrected_tumor_alt"]}
    unassessed = {key for key in baseline if counts[key][0] is None or (
        key in alt2 and (counts[key][1] is None or counts[key][1][0] < POLICY["minimum_normal_depth"])
    )}
    removed = {key for key in (baseline & alt2) - unassessed if counts[key][1][1] >= POLICY["minimum_normal_alt"]}
    treated = baseline - removed
    removed_negative = removed - truth - other
    challenge_negative = challenge - truth - other
    return {
        "schema": "wes_alt2_native_il_replay.v1", "reference": "GRCh38", "policy": POLICY,
        "scope": "Exploratory native IL exact-SNV panel, with panel-conditional false-positive proxies",
        "truth_denominator": len(truth), "coordinates": len(loci), "corrected_alt2_truth_denominator": len(truth & alt2),
        "truth": {"not_discovered": sorted(truth - discovered), "baseline_uncalled": sorted(truth & (discovered - baseline)),
                  "lost": sorted(truth & removed), "retained": sorted(truth & treated)},
        "all_scoped_calls": comparison(truth, baseline, treated, other),
        "corrected_alt2": comparison(truth & alt2, baseline & alt2, treated & alt2, other),
        "exact_ll_challenge": {
            "allele_count": len(challenge), "negative_denominator": len(challenge_negative),
            **comparison(truth & challenge, baseline & challenge, treated & challenge, other),
        },
        "removed_calls": sorted(removed), "removed_fp": sorted(removed_negative), "gained_fp": [],
        "removed_exact_ll_challenge_negative": sorted(removed & challenge_negative),
        "removed_indeterminate": sorted(removed & other), "unassessed_calls": sorted(unassessed),
        "prespecified_success": bool(removed & challenge_negative) and not bool(removed & truth),
        "native_stages": stage_counts,
        "inputs": {"plan": plan_binding, **stage_bindings, "recount": recount_binding},
        "implementation": {"sha256": sha256(Path(__file__)), "python": sys.version.split()[0]},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("plan", "candidates", "prepared", "predictions", "calls", "recount", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--plan-sha256", required=True)
    args = parser.parse_args()
    try:
        if os.path.lexists(args.output):
            raise FileExistsError(f"output already exists: {args.output}")
        report = replay(args)
        with tempfile.TemporaryDirectory(prefix=".native-il-replay-", dir=args.output.parent) as new:
            stage = Path(new) / "report.json"
            stage.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
            os.link(stage, args.output)
    except (OSError, EOFError, ValueError, KeyError, IndexError, TypeError, csv.Error) as error:
        parser.exit(2, f"native IL replay failed: {error}\n")


if __name__ == "__main__":
    main()
