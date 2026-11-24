#!/usr/bin/env python3
"""Freeze the unused portion of the prior native WES ALT2 cohort census."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path

from package_wes_weak_reference import atomic_json, pinned_json


PINS = {
    "cohort-frame.json": "69a0b3d6fce49a1426226909bdba14f628ecf980003acb63b46fdc9ed66cadb5",
    "encoder-census/source-frame.json": "4c46a734c6a0bc8f0a832dec50f5df6461dec4b5d700b8cfd553acd59f0608ec",
    "encoder-census/report.json": "5d1e02e9b752df752060d19c307776b73758c5187a6eadfcc1769b8cb572edef",
    "model-test-manifest.json": "0246af9453b8b4771e8ba7554f7526ea26d79c83716f5a058252f11ca6010358",
    "verification.json": "95ba7484fa70be12da45897640921d9008163e4ab00193b5f7161e7fe2cc74ca",
}
WEAK_SHA = "1f504ce92507beda25244e5c6be65c09ad039f9445796d2265a0ecaa006e75d3"


def exact_index(rows):
    table = {}
    bases = {"A", "C", "G", "T"}
    for row in rows:
        sample = row["sample_id"]
        chrom, position, ref, alt = row["key"]
        if (not isinstance(sample, str) or not sample or not isinstance(chrom, str) or not chrom
                or type(position) is not int or position < 1
                or not isinstance(ref, str) or not isinstance(alt, str)
                or ref not in bases or alt not in bases or ref == alt):
            raise ValueError("invalid canonical sample and SNV identity")
        key = sample, (chrom, position, ref, alt)
        if key in table:
            raise ValueError(f"duplicate exact sample and allele {key}")
        table[key] = row
    return table


def select(source_rows, census_rows, prior_rows, weak_rows):
    source = exact_index(source_rows)
    census = exact_index(census_rows)
    previous = exact_index(prior_rows)
    weak = exact_index(weak_rows)
    if source.keys() != census.keys() or not previous.keys() <= census.keys():
        raise ValueError("census and earlier feature packet identities differ")
    if any(row["training_target"] is not None for row in (*source.values(), *census.values(), *previous.values())):
        raise ValueError("census input must stay unlabeled")
    strict = {key for key, row in census.items() if row["model_ALT2_profile"] is True}
    return {
        "strict_profiles": len(strict), "strict_previously_tested": len(strict & previous.keys()),
        "strict_weak_packet_excluded": len((strict - previous.keys()) & weak.keys()),
        "rows": [
            {**source[key], "RNA_observations": census[key].get("support", {}).get("tumor_rna")}
            for key in sorted(strict - previous.keys() - weak.keys())
        ],
    }


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ("prior", "weak", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    if args.out.resolve() == args.prior.resolve():
        parser.error("use a fresh output directory")
    files = {name: pinned_json(args.prior / name, sha) for name, sha in PINS.items()}
    initial = files["cohort-frame.json"]
    source = files["encoder-census/source-frame.json"]
    census = files["encoder-census/report.json"]
    old = files["model-test-manifest.json"]
    weak = pinned_json(args.weak, WEAK_SHA)
    if (source["cohort_frame_sha256"] != PINS["cohort-frame.json"]
            or census["frame_sha256"] != PINS["encoder-census/source-frame.json"]
            or old["exact_novelty_verification_sha256"] != PINS["verification.json"]
            or source["evidence_sha256"] != initial["evidence_sha256"]
            or digest(args.prior / "evidence.json") != source["evidence_sha256"]
            or len(source["rows"]) != 563 or len(old["rows"]) != 100):
        raise ValueError("census provenance mismatch")
    selection = select(source["rows"], census["rows"], old["rows"], weak["rows"])
    if selection["strict_profiles"] != 223 or selection["strict_previously_tested"] != 74:
        raise ValueError("unexpected census coverage")
    pick = selection["rows"]
    if not pick:
        raise ValueError("no untested strict rows")
    targets = [{"sample_id": r["sample_id"], "patient_id": r["sample_id"].rsplit("_", 1)[1],
                "reference_key": r["key"]} for r in pick]
    frame = {
        **selection, "inputs_sha256": {**PINS, "weak_reference_dataset": WEAK_SHA},
        "evidence_sha256": source["evidence_sha256"], "selection_used_predictions": False,
        "selected_by_donor": dict(Counter(row["patient_id"] for row in targets)),
    }
    atomic_json(args.out / "cohort-frame.json", frame)
    atomic_json(args.out / "targets.json", targets)


if __name__ == "__main__":
    main()
