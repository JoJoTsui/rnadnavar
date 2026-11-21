#!/usr/bin/env python3
"""Replay fixed WES normal-coverage fallbacks against the archived exact SNV evaluator."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import platform
import re
import tempfile
from collections import Counter
from pathlib import Path

MODES = ("dna", "dna-rna")
MEMBERSHIP = "entire_original_REF_span_before_normalization"
MIN_DEPTH = 20
MIN_ALT = 2
ALLELE_COLUMNS = ("CHROM", "POS", "REF", "ALT")


def read_bound(path, expected=None):
    payload = path.read_bytes()
    binding = {"path": str(path), "size": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}
    if expected is not None and (
        binding["sha256"] != expected["sha256"] or len(payload) != expected.get("size", len(payload))
    ):
        raise ValueError(f"checksum or size mismatch for {path}")
    return payload, binding


def frozen(record):
    return read_bound(Path(record["path"]), record)[0]


def same_binding(left, right):
    return all(left[field] == right[field] for field in ("sha256", "size"))


def canonical_key(chrom, pos, ref, alt):
    key = (chrom, int(pos), ref, alt)
    if not chrom or key[1] < 1 or len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        raise ValueError(f"invalid canonical SNV {key}")
    return key


def add_unique(keys, key):
    if key in keys:
        raise ValueError(f"duplicate canonical SNV {key}")
    keys.add(key)


def vcf_snvs(payload):
    if payload.startswith(b"\x1f\x8b"):
        payload = gzip.decompress(payload)
    keys = set()
    for line in payload.decode("utf-8").splitlines():
        if line.startswith("#"):
            continue
        chrom, pos, _, ref, alt, _, fltr, *_ = line.split("\t")
        if len(ref) != 1 or len(alt) != 1:
            continue
        if fltr != "PASS":
            raise ValueError("frozen normalized SNV is not PASS")
        add_unique(keys, canonical_key(chrom, pos, ref, alt))
    return keys


def evaluator_snvs(payload):
    keys = set()
    dispositions = {tag: set() for tag in ("TP", "FP", "FN")}
    for row in csv.DictReader(io.StringIO(payload.decode("utf-8"), newline=""), strict=True):
        tag = row["tag"]
        query = row["REF"], row["ALT"]
        truth = row["REF.truth"], row["ALT.truth"]
        query_snv = all(len(base) == 1 for base in query)
        truth_snv = all(len(base) == 1 for base in truth)
        if not query_snv and not truth_snv:
            continue
        if tag not in dispositions or (tag == "TP" and (query != truth or not query_snv)):
            raise ValueError("unsupported or inexact som.py SNV disposition")
        key = canonical_key(row["CHROM"], row["POS"], *(truth if tag == "FN" else query))
        add_unique(keys, key)
        dispositions[tag].add(key)
    return dispositions


def read_counts(payload, count_columns):
    reader = csv.DictReader(io.StringIO(payload.decode("utf-8"), newline=""), strict=True)
    if reader.fieldnames != [*ALLELE_COLUMNS, *count_columns]:
        raise ValueError(f"invalid count table columns for {count_columns}")
    counts = {}
    for row in reader:
        key = canonical_key(*(row[name] for name in ALLELE_COLUMNS))
        if key in counts or None in row or any(row[name] is None for name in count_columns):
            raise ValueError(f"duplicate canonical SNV or malformed count row for {key}")
        entries = [row[name] for name in count_columns]
        if len(entries) == 1:
            count = int(entries[0])
            if count < 0:
                raise ValueError(f"negative tumor ALT count for {key}")
            counts[key] = count
        elif entries == ["", ""]:
            counts[key] = None
        else:
            depth, alt = map(int, entries)
            if not 0 <= alt <= depth:
                raise ValueError(f"invalid normal depth or ALT count for {key}")
            counts[key] = (depth, alt)
    return counts


def classify(observed):
    if observed is None or observed[0] < MIN_DEPTH:
        return "unassessed"
    return "remove" if observed[1] >= MIN_ALT else "retain"


def exact_counts(dispositions, scopes, removed):
    measures = {}
    for name, scope in scopes.items():
        original_tp, original_fp, original_fn = (dispositions[key] & scope for key in ("TP", "FP", "FN"))
        measures[name] = {
            "tp": len(original_tp - removed), "fp": len(original_fp - removed),
            "fn": len(original_fn) + len(original_tp & removed),
        }
    return measures


def arm_outcomes(arm, truth, truth_path, reference_path, bed_sha):
    inputs = arm["inputs"]
    metrics = json.loads(frozen(inputs["metrics"]))
    if (metrics["status"], metrics["evaluator"], metrics["genotype_matching"],
        metrics["query_filter"], metrics["membership"], metrics["scoring_bed_sha256"]) != (
            "COMPLETE", "hap.py/som.py", False, "PASS_only", MEMBERSHIP, bed_sha):
        raise ValueError("archive requires completed site-only PASS som.py scoring on the frozen territory")
    if (metrics["query"]["membership_fixed_before_normalization"] is not True
            or not same_binding(metrics["query"]["vcf"], inputs["query"])):
        raise ValueError("frozen normalized query differs from the evaluator metrics")
    command = json.loads(frozen(inputs["command"]))
    argv = command["argv"]
    truth_index = argv.index("-N") + 1
    if (command["status"] != "COMPLETE" or command["returncode"] != 0 or any(
        Path(bound).resolve() != Path(used).resolve()
        for bound, used in (
            (truth_path, argv[truth_index]), (inputs["query"]["path"], argv[truth_index + 1]),
            (reference_path, argv[argv.index("-r") + 1]),
        )
    )):
        raise ValueError("archived evaluator command does not bind the frozen truth, query and reference")
    query = vcf_snvs(frozen(inputs["query"]))
    outcomes = evaluator_snvs(frozen(inputs["features"]))
    expected = {"TP": truth & query, "FP": query - truth, "FN": truth - query}
    snv = metrics["primary"]["SNV"]
    if (outcomes != expected or any(len(keys) != snv[tag.lower()] for tag, keys in expected.items())
            or snv["unk"] != 0 or snv["ambi"] != 0):
        raise ValueError("exact SNV outcomes disagree with the original som.py evaluation")
    return query, outcomes


def authenticate_alternate(path, receipt_path, digest_field, count_columns, primary, protocol, observations):
    raw, receipt_binding = read_bound(receipt_path)
    receipt = json.loads(raw)
    if (receipt["reference"] != "GRCh38" or receipt["primary_counts_sha256"] != primary
            or receipt["protocol_sha256"] != protocol or receipt["observations"] != observations
            or not re.fullmatch(r"[0-9a-f]{64}", receipt["normal_binding"]["sampled_bam_sha256"])):
        raise ValueError(f"alternate recount receipt changed frame or has incomplete provenance: {receipt_path}")
    raw, counts_binding = read_bound(path, {"sha256": receipt[digest_field]})
    return read_counts(raw, count_columns), {"counts": counts_binding, "receipt": receipt_binding,
                                            "normal_binding": receipt["normal_binding"]}


def replay(args):
    raw, archive_binding = read_bound(args.archive, {"sha256": args.archive_sha256})
    archive = json.loads(raw)
    if (archive["schema"] != "candidate_vcf.wes_alt2_matched_normal.v1" or archive["scope"] != "development_only"
            or archive["rule"] != {"minimum_normal_depth": MIN_DEPTH, "minimum_normal_alt": MIN_ALT}):
        raise ValueError("expected the frozen matched-normal development archive with the fixed cutoff")
    frame = archive["frame"]
    protocol = json.loads(frozen(frame["protocol"]))
    territory = protocol["territory"]
    if (protocol["schema"] != "seqc2.final_vcf_prepared.v1" or protocol["status"] != "COMPLETE"
            or territory["membership"] != MEMBERSHIP or territory["scoring"]["bases"] != archive["callable_bases"]
            or territory["scoring_bed_sha256"] != frame["bed"]["sha256"]
            or Path(protocol["frozen_inputs"]["reference"]["path"]).resolve() != Path(frame["reference"]["path"]).resolve()):
        raise ValueError("frozen scoring frame disagrees with the protocol")
    frozen(frame["bed"])
    truth_source = protocol["truth"]["publisher_pass"]
    if (truth_source["membership_fixed_before_normalization"] is not True
            or not same_binding(truth_source["vcf"], frame["publisher_pass"])):
        raise ValueError("frozen normalized truth differs from the protocol")
    truth = vcf_snvs(frozen(frame["publisher_pass"]))
    outcomes = {
        mode: arm_outcomes(archive["arms"][mode], truth, frame["publisher_pass"]["path"],
                           frame["reference"]["path"], frame["bed"]["sha256"]) for mode in MODES
    }

    union = truth.union(*(query for query, _ in outcomes.values()))
    tumor_binding = archive["evidence"]["tumor"]["inputs"]["evidence_counts"]
    tumor = read_counts(frozen(tumor_binding), ("tumor_dna_alt_count",))
    if union - tumor.keys():
        raise ValueError("missing corrected tumor evidence for callable SNVs")
    alt2 = {key for key in union if tumor[key] == 2}
    denominators = {"SNV": len(truth), "ALT2": len(truth & alt2)}
    if denominators != archive["truth_denominators"] or len(alt2) != archive["corrected_ALT2_alleles"]:
        raise ValueError("corrected-ALT2 union or truth denominators differ from the frozen archive")

    raw, ll_binding = read_bound(args.ll_counts, archive["evidence"]["normal"]["inputs"]["counts"])
    ll = read_counts(raw, ("normal_dna_depth", "normal_dna_alt_count"))
    fd, fd_binding = authenticate_alternate(args.fd_counts, args.fd_receipt, "alternate_counts_sha256",
        ("fd_normal_depth", "fd_normal_alt"), ll_binding["sha256"], frame["protocol"]["sha256"], len(alt2))
    il, il_binding = authenticate_alternate(args.il_counts, args.il_receipt, "counts_sha256",
        ("il_normal_depth", "il_normal_alt"), ll_binding["sha256"], frame["protocol"]["sha256"], len(alt2))
    if any(table.keys() != alt2 for table in (ll, fd, il)):
        raise ValueError("normal count tables must each cover the exact corrected-ALT2 union")

    primary = {key: classify(ll[key]) for key in alt2}
    alternate = {name: {key: classify(table[key]) for key in alt2} for name, table in (("il", il), ("fd", fd))}
    states = {"ll_only": primary}
    for name, state in alternate.items():
        states[f"ll_{name}"] = {key: state[key] if first == "unassessed" else first for key, first in primary.items()}

    scopes = {"SNV": union, "ALT2": alt2}
    arms = {}
    for mode, (query, dispositions) in outcomes.items():
        baseline = exact_counts(dispositions, scopes, set())
        if baseline != archive["arms"][mode]["baseline"]:
            raise ValueError(f"{mode} baseline full-SNV or corrected-ALT2 counts differ from the frozen archive")
        arm = {"baseline": baseline}
        for name, state in states.items():
            removed = {key for key in query & alt2 if state[key] == "remove"}
            arm[name] = {
                **exact_counts(dispositions, scopes, removed), "removed_tp": sorted(removed & dispositions["TP"]),
                "removed_fp": sorted(removed & dispositions["FP"]),
                "unassessed_calls": sum(state[key] == "unassessed" for key in query & alt2),
            }
        if any(arm["ll_only"][name] != archive["arms"][mode]["counterfactual"][name] for name in denominators):
            raise ValueError(f"{mode} LL-only counts differ from the frozen archive")
        arm["il_improves_alt2_fp_without_snv_tp_loss"] = (
            arm["ll_il"]["ALT2"]["fp"] < arm["ll_only"]["ALT2"]["fp"] and not arm["ll_il"]["removed_tp"]
        )
        arms[mode] = arm

    undercovered = {key for key, state in primary.items() if state == "unassessed"}
    patterns = Counter((alternate["il"][key], alternate["fd"][key]) for key in undercovered)
    return {
        "schema": "wes_alt2_normal_coverage_replay.v1", "reference": "GRCh38",
        "scope": "same-donor SEQC2 HCC1395/HCC1395BL WES technical comparison on archived Round 4 callable SNVs",
        "transfer_scope": "Library and shared-donor effects limit inference across donors and across WES/RNA assays.",
        "callable_bases": archive["callable_bases"], "corrected_ALT2_alleles": len(alt2),
        "truth_denominators": denominators, "rule": archive["rule"], "arms": arms,
        "prespecified_success": all(arm["il_improves_alt2_fp_without_snv_tp_loss"] for arm in arms.values()),
        "ll_undercoverage_replication": {
            "alleles": len(undercovered),
            "patterns": [{"il": il_state, "fd": fd_state, "alleles": count}
                         for (il_state, fd_state), count in sorted(patterns.items())],
        },
        "inputs": {"archive": archive_binding, "frame": frame, "tumor_counts": tumor_binding,
                   "ll_counts": ll_binding, "il": il_binding, "fd": fd_binding,
                   "evaluator": {mode: archive["arms"][mode]["inputs"] for mode in MODES}},
        "environment": {"python": platform.python_version(), "replay_sha256": read_bound(Path(__file__))[1]["sha256"]},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("archive", "ll-counts", "fd-counts", "fd-receipt", "il-counts", "il-receipt", "output"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--archive-sha256", required=True)
    args = parser.parse_args()
    try:
        if os.path.lexists(args.output):
            raise FileExistsError(f"output already exists: {args.output}")
        report = replay(args)
        with tempfile.TemporaryDirectory(prefix=".normal-replay-", dir=args.output.parent) as stage:
            path = Path(stage) / "report.json"
            path.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
            os.link(path, args.output)
    except (OSError, EOFError, ValueError, KeyError, IndexError, TypeError, csv.Error) as error:
        parser.exit(2, f"normal coverage replay failed: {error}\n")


if __name__ == "__main__":
    main()
