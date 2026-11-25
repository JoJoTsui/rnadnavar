#!/usr/bin/env python3
"""Measure benchmark FP pattern coverage from an upstream admission ledger."""

import argparse
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import NamedTemporaryFile

MODES = ("DNA", "DNA+RNA")
KINDS = ("SNV", "insertion", "deletion")
HOLDOUT = ("chr1", "chr21", "chr22")
CHROM = re.compile(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)")
ALLELE = re.compile(r"[ACGT]+")
UNASSESSABLE = "unassessable"
TARGETS = ("Reference", "Germline")


def unique_members(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate JSON member")
    return result


def text(value):
    return isinstance(value, str) and bool(value) and value == value.strip()


def read_benchmark(path):
    raw = path.read_bytes()
    document = json.loads(raw, object_pairs_hook=unique_members)
    fit = document["canonical_fit"]
    if (not isinstance(fit, dict) or not fit
            or not all(text(k) and text(v) for k, v in fit.items())
            or len(set(fit.values())) != len(fit)):
        raise ValueError("canonical_fit must contain one sample per linked group")
    modes = document["modes"]
    if not isinstance(modes, dict) or not set(modes) <= set(MODES):
        raise ValueError("benchmark modes must use DNA or DNA+RNA")
    totals = document["fp_totals"]
    if not isinstance(totals, dict) or totals.keys() != modes.keys():
        raise ValueError("fp_totals must name the same arms as modes")
    for mode, kinds in modes.items():
        if not isinstance(kinds, dict) or not set(kinds) <= set(KINDS):
            raise ValueError("unsupported benchmark variant kind")
        mode_totals = totals[mode]
        if not isinstance(mode_totals, dict) or mode_totals.keys() != kinds.keys():
            raise ValueError(f"fp_totals for {mode} must name the same kinds as modes")
        for kind, strata in kinds.items():
            if not isinstance(strata, dict) or not all(
                    text(cell) and type(count) is int and count > 0 for cell, count in strata.items()):
                raise ValueError("benchmark cell counts must be positive integers")
            expected = mode_totals[kind]
            if type(expected) is not int or expected < 0 or sum(strata.values()) != expected:
                raise ValueError(f"FP mass mismatch for {mode}/{kind}")
    return fit, modes, hashlib.sha256(raw).hexdigest()


def exclude(row, fit):
    sample, tier = row["sample"], row["tier"]
    if not text(sample) or sample not in fit:
        return "sample_not_in_canonical_fit"
    chrom, position, ref, alt = row["key"]
    if not text(chrom) or not CHROM.fullmatch(chrom):
        return "invalid_contig"
    if chrom in HOLDOUT:
        return "holdout_chromosome"
    if (type(position) is not int or position < 1
            or not all(text(allele) and ALLELE.fullmatch(allele) for allele in (ref, alt)) or ref == alt):
        return "invalid_allele"
    if len(ref) == len(alt):
        kind = "SNV" if len(ref) == 1 else None
    else:
        if min(len(ref), len(alt)) != 1:
            return "complex_length_change"
        kind = "insertion" if len(ref) < len(alt) else "deletion"
    if kind is None or kind != row["kind"] or not text(row["cell"]):
        return "invalid_kind_or_cell"
    if tier == "masked":
        return "masked_tier" if row["target"] is None else "masked_row_target_not_null"
    if tier == "weak":
        return "weak_tier"
    if tier != "supervised" or row["target"] not in TARGETS:
        return "invalid_tier_or_target"
    if row["evidence"] != "verified":
        return "evidence_not_verified"
    if row["feature_verified"] is not True or row["novelty_verified"] is not True:
        return "feature_or_novelty_not_verified"
    if kind != "SNV" and row["haplotype_verified"] is not True:
        return "haplotype_not_verified"
    return None


def read_ledger(path, fit):
    digest = hashlib.sha256()
    rows, excluded, variants = Counter(), Counter(), Counter()
    groups = defaultdict(set)
    seen = set()
    with path.open("rb") as source:
        for line_number, line in enumerate(source, 1):
            digest.update(line)
            try:
                row = json.loads(line, object_pairs_hook=unique_members)
                reason = exclude(row, fit)
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"invalid ledger row {line_number}: {exc}") from exc
            if reason:
                excluded[reason] += 1
                if reason not in ("weak_tier", "masked_tier"):
                    rows["rejected"] += 1
                continue
            group = fit[row["sample"]]
            identity = (group, *row["key"])
            if identity in seen:
                raise ValueError(f"duplicate admitted variant at ledger row {line_number}")
            seen.add(identity)
            cell = (row["kind"], row["cell"])
            variants[cell] += 1
            groups[cell].add(group)
            rows["admitted"] += 1
    return rows, excluded, variants, groups, digest.hexdigest()


def coverage(modes, variants, groups, min_rows, min_groups):
    arms, missing = {}, []
    kind_support = {
        kind: (sum(count for (variant, _), count in variants.items() if variant == kind),
               len(set().union(*(ids for (variant, _), ids in groups.items() if variant == kind))))
        for kind in KINDS[1:]
    }
    for mode in MODES:
        per_kind = {}
        for kind in KINDS:
            counts = modes.get(mode, {}).get(kind, {})
            cells = {}
            for cell, fp in counts.items():
                key = (kind, cell)
                rows, donors = variants[key], len(groups.get(key, ()))
                cells[cell] = {
                    "fp_count": fp, "qualified_variants": rows, "groups": donors,
                    "meets_variant_floor": rows >= min_rows, "meets_group_floor": donors >= min_groups,
                    "covered": cell != UNASSESSABLE and rows >= min_rows and donors >= min_groups,
                }
            den = sum(counts.values())
            num = sum(cell["fp_count"] for cell in cells.values() if cell["covered"])
            if kind not in modes.get(mode, {}):
                missing.append(f"modes.{mode}.{kind}")
                den = None
            per_kind[kind] = {"fp_denominator": den, "fp_numerator": num,
                              "fp_fraction": num / den if den else None, "cells": cells}
        aggregates = {}
        for name, kinds in (("overall", KINDS), ("snv", ("SNV",)), ("indel", KINDS[1:])):
            parts = [per_kind[kind] for kind in kinds]
            den = sum(p["fp_denominator"] for p in parts) if all(p["fp_denominator"] is not None for p in parts) else None
            num = sum(p["fp_numerator"] for p in parts) if den is not None else None
            aggregates[name] = {"fp_denominator": den, "fp_numerator": num,
                                "fp_fraction": num / den if den else None}
        checks = {f"{name}_fraction": None if m["fp_denominator"] is None else
                  100 * m["fp_numerator"] >= 95 * m["fp_denominator"]
                  for name, m in aggregates.items()}
        for kind in KINDS[1:]:
            stats = per_kind[kind]
            covered = any(c["covered"] for c in stats["cells"].values())
            if stats["fp_denominator"] == 0:
                qualified, donors = kind_support[kind]
                covered = qualified >= min_rows and donors >= min_groups
            checks[f"covered_{kind}_cell"] = covered
        arms[mode] = {"kinds": per_kind, **aggregates, "checks": checks}
    return arms, missing


def write_report(path, report):
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, prefix=".tmp-", delete=False) as handle:
        temp = Path(handle.name)
        try:
            json.dump(report, handle, indent=2)
            handle.write("\n")
            handle.close()
            temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("benchmark_json", "eligible_jsonl", "output_json"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--min-eligible-rows", type=int, default=20)
    parser.add_argument("--min-groups", type=int, default=3)
    args = parser.parse_args()
    if min(args.min_eligible_rows, args.min_groups) < 1:
        parser.error("coverage floors must be at least one")
    try:
        sources = (args.benchmark_json, args.eligible_jsonl)
        if any(args.output_json.resolve() == source.resolve() for source in sources):
            raise ValueError("output must be distinct from input")
        fit, modes, benchmark_sha = read_benchmark(args.benchmark_json)
        rows, excluded, variants, groups, ledger_sha = read_ledger(args.eligible_jsonl, fit)
        arms, missing = coverage(modes, variants, groups, args.min_eligible_rows, args.min_groups)
        passed = rows["rejected"] == 0 and all(all(a["checks"].values()) for a in arms.values())
        result = None if missing else "pass" if passed else "fail"
        profile_cells = {(kind, cell) for kinds in modes.values() for kind, strata in kinds.items() for cell in strata}
        out_of_profile = [
            {"kind": kind, "cell": cell, "rows": count, "groups": len(groups[kind, cell])}
            for (kind, cell), count in sorted(variants.items()) if (kind, cell) not in profile_cells
        ]
        report = {
            "analysis_only": True, "label": "ANALYSIS ONLY",
            "disclaimer": "Coverage measurement does not authorize release.",
            "result": result, "missing": missing,
            "config": {"min_eligible_rows": args.min_eligible_rows, "min_groups": args.min_groups,
                       "required_fp_percent": 95, "thresholds_depend_on_normal_depth": False},
            "inputs": {"benchmark_json": {"sha256": benchmark_sha}, "eligible_jsonl": {"sha256": ledger_sha}},
            "rows": {"admitted": rows["admitted"], "rejected": rows["rejected"], "excluded_by_reason": dict(excluded)},
            "holdout": {"excluded_rows": excluded["holdout_chromosome"]},
            "qualified_out_of_profile": out_of_profile,
            "arms": arms,
        }
        write_report(args.output_json, report)
    except (OSError, TypeError, ValueError, KeyError) as exc:
        print(f"coverage input/output error: {exc}", file=sys.stderr)
        return 2
    return 3 if missing else 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
