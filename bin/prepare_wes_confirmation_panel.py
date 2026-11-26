#!/usr/bin/env python3
"""Prepare a blinded, evidence-only validation pilot from frozen WES candidates."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import hmac
import json
from pathlib import Path
import platform
import secrets
from tempfile import TemporaryDirectory

import polars as pl

from audit_wes_reference_opportunity import (
    KEY, KINDS, allele_kind, checked, digest, paired_evidence, read, required_zero_alt_depth,
)

SEED = "seq2neo-v35-three-class-assay-pilot-v1"
CAP = 8


def draw(cells, secret, cap=CAP):
    eligible = {}
    reviewer, key = [], []
    seen = set()
    for (sample, kind, pool), alleles in sorted(cells.items()):
        entries = []
        for allele in alleles:
            identity = sample, tuple(allele)
            if identity in seen or allele_kind(*allele[2:]) != kind:
                raise ValueError("Duplicate or misclassified panel allele")
            seen.add(identity)
            payload = json.dumps(identity, separators=(",", ":")).encode()
            priority = sha256(SEED.encode() + b"\0" + payload).digest()
            case = hmac.digest(secret, b"case\0" + payload, "sha256").hex()
            entries.append((priority, case, allele))
        picked = sorted(entries) if pool == "protected_somatic" else sorted(entries)[:cap]
        eligible["|".join((sample, kind, pool))] = {"eligible": len(entries), "selected": len(picked)}
        sample_code = hmac.digest(secret, b"sample\0" + sample.encode(), "sha256").hex()
        reviewer.extend({"case_id": case, "sample_code": sample_code, "allele": allele}
                        for _, case, allele in picked)
        key.extend({"case_id": case, "sample": sample, "sample_code": sample_code,
                    "allele": allele, "kind": kind, "nomination_pool": pool}
                   for _, case, allele in picked)
    return sorted(reviewer, key=lambda item: item["case_id"]), key, eligible


def extra(indel):
    if indel:
        match = pl.col("tumor_haplotype_evidence").struct.field("alt") == 1
    else:
        match = ((pl.col("tumor_concordant_alt_fragments") == 1)
                 & (pl.col("tumor_alt") == 1) & (pl.col("tumor_alt_reads") == 2)
                 & (pl.col("normal_alt_reads") == 0))
    return [match.fill_null(False).alias("one_tumor_alt")]


def collect(args):
    cohort = read(args.cohort)
    path = checked(args.candidates / "complete.json", cohort["candidate_cohort_sha256"])
    manifest = read(path)
    if cohort["status"] != "COMPLETE" or manifest["samples"] != cohort["samples"]:
        raise ValueError("Frozen tensor completion manifest required")
    protected = read(checked(args.protected, args.protected_sha256))
    review = read(args.review / "summary.json")
    for file in (args.cohort, path, args.protected):
        checked(file, review["source_sha256"][str(file)])
    status = read(args.identity / "label-status.json")
    specimens = read(args.identity / "specimen-metadata.json")
    fingerprints = read(args.identity / "summary.json")
    for file in (args.review / "summary.json",
                 args.identity / "specimen-metadata.json", args.identity / "summary.json"):
        checked(file, status["inputs_sha256"][str(file)])
    pairs = {row["sample"] for row in fingerprints["identity_rows"] if row["screen"] == "pass"}
    eligible_samples = {row["sample"] for row in specimens["samples"]
                        if row["status"] == "peripheral_blood_lymphocytes"} & pairs
    if len(eligible_samples) != status["samples_with_normal_tissue_metadata_and_pair_match"]:
        raise ValueError("Fingerprint and blood-normal roster did not reconcile")
    guarded = defaultdict(set)
    cells = defaultdict(list)
    for row in protected["rows"]:
        chrom, pos, ref, alt = row["key"]
        allele = (chrom, pos + 1, ref, alt)
        guarded[row["sample"]].add(allele)
        cells[row["sample"], allele_kind(ref, alt), "protected_somatic"].append(allele)
    if sum(map(len, guarded.values())) != protected["count"]:
        raise ValueError("Protected control census mismatch")
    depth = required_zero_alt_depth(.01, .95)
    screen = {}
    for sample in sorted(eligible_samples | set(guarded)):
        germline = {}
        if sample in eligible_samples:
            for kind in KINDS:
                for pool in ("germline_proposal", "paired_ref_opportunity_1pct",
                             "one_tumor_alt_fragment"):
                    cells[sample, kind, pool] = []
            screen[sample] = {kind: Counter() for kind in KINDS}
            receipt = review["sample_receipts"][sample]
            proposals = read(checked(args.review / f"{sample}.json", receipt["sha256"]))
            if len(proposals["rows"]) != receipt["proposed"]:
                raise ValueError("Germline proposal count differs from review receipt")
            for row in proposals["rows"]:
                if row["sample"] != sample or row["proposed_class"] != "Germline":
                    raise ValueError("Unexpected candidate in Germline proposal receipt")
                allele = tuple(row["allele"])
                if allele in germline or allele in guarded[sample]:
                    raise ValueError("Duplicate or protected Germline proposal")
                germline[allele] = row["kind"]
        verified_proposals = set()
        verified_protected = 0
        for frame in paired_evidence(args.candidates, sample, manifest["receipts"][sample],
                                     guarded[sample], extra_columns=extra):
            verified_protected += frame["protected"].fill_null(False).sum()
            if sample not in eligible_samples:
                continue
            for *coordinates, kind, normal, tumor, status_t, one_alt, provisional, protected in frame.select(
                *KEY, "kind", "normal", "tumor", "tumor_status", "one_tumor_alt",
                "provisional", "protected",
            ).iter_rows():
                counts = screen[sample][kind]
                counts["staged"] += 1
                if protected or provisional:
                    counts["protected" if protected else "index_provisional"] += 1
                    continue
                allele = tuple(coordinates)
                if allele in germline:
                    if germline[allele] != kind:
                        raise ValueError("Germline proposal kind differs from staged kind")
                    verified_proposals.add(allele)
                    pool = "germline_proposal"
                elif normal is not None and tumor is not None and min(normal, tumor) >= depth:
                    pool = "paired_ref_opportunity_1pct"
                elif normal is not None and status_t == "focal_alt" and one_alt:
                    pool = "one_tumor_alt_fragment"
                else:
                    counts["outside_pilot_pools"] += 1
                    continue
                counts["eligible"] += 1
                cells[sample, kind, pool].append(allele)
        if verified_protected != len(guarded[sample]) or verified_proposals != set(germline):
            raise ValueError(f"Staged key or index provenance did not reconcile: {sample}")
    return cells, {
        "screened_samples": sorted(eligible_samples),
        "staged_samples": cohort["samples"],
        "staged_by_kind": cohort["variant_counts"],
        "screened_site_flow": screen,
        "reference_sha256": review["reference_sha256"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cohort", "candidates", "protected", "review", "identity", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--protected-sha256", required=True)
    args = parser.parse_args()
    cells, scope = collect(args)
    reviewer, key, strata = draw(cells, secrets.token_bytes(32))
    if args.output.exists():
        raise FileExistsError(args.output)
    with TemporaryDirectory(prefix=".confirmation-panel-", dir=args.output.parent) as scratch:
        stage = Path(scratch) / "packet"
        stage.mkdir(mode=0o700)
        private = stage / "operator-only"
        private.mkdir(mode=0o700)
        reviewer_path = stage / "reviewer.json"
        key_path = private / "private-key.json"
        for path, data in ((reviewer_path, reviewer), (key_path, key)):
            path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
        manifest = {
            "status": "BLINDED_ASSAY_PILOT_ONLY",
            "reference": "GRCh38",
            "python": platform.python_version(),
            "polars": pl.__version__,
            "seed": SEED,
            "cap_per_cell": CAP,
            "selected": len(key),
            "by_pool": Counter(row["nomination_pool"] for row in key),
            "by_kind": Counter(row["kind"] for row in key),
            "canonical_sample_count": len({row["sample"] for row in key}),
            "strata": strata,
            **scope,
            "supervised_labels": 0,
            "source_sha256": {str(p): digest(p) for p in (
                args.cohort, args.candidates / "complete.json", args.protected,
                args.review / "summary.json", args.identity / "label-status.json",
                Path(__file__), Path(__file__).with_name("audit_wes_reference_opportunity.py"),
            )},
            "packet_sha256": {str(path.relative_to(stage)): digest(path)
                              for path in (reviewer_path, key_path)},
        }
        (private / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        stage.rename(args.output)


if __name__ == "__main__":
    main()
