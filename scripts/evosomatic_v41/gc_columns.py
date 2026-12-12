"""Measure the effect of VCF sample order. Emit counts only, never replacement labels."""

import argparse
import csv
import importlib.util
import json
from collections import Counter
from pathlib import Path

import pysam
from gate import ROSTER
from selection import digest, encode, read_checked, require, write

MANIFEST = "05602cf063e96e15d9c4c9485a854446c79d0d8d39c8fc68e9e7bf3664ac4cdc"
SELECTOR = "abe86e0c1d05e597657dfe6f6a536a7b921dca4a7550165a88ebefd03da09ae3"
HISTORICAL = "PRJNA298376_4060"


def tumor_sample(samples, caller, stem):
    expected = {
        "mutect2": [stem + "DN", stem + "DT"],
        "deepsomatic": [stem + "DT"],
        "strelka": ["NORMAL", "TUMOR"],
    }[caller]
    require(sorted(samples) == sorted(expected), "ambiguous DNA sample columns")
    return expected[-1]


def tumor_copy(source, dest, caller, stem):
    with pysam.VariantFile(source) as vcf:
        tumor = tumor_sample(list(vcf.header.samples), caller, stem)
        vcf.subset_samples([tumor])
        with pysam.VariantFile(dest, "wz", header=vcf.header) as out:
            for record in vcf:
                out.write(record)
    pysam.tabix_index(str(dest), preset="vcf")


def labels(path):
    result = set()
    with pysam.VariantFile(path) as vcf:
        for r in vcf:
            require(
                r.alts and len(r.alts) == 1 and len(r.filter) == 1,
                "ambiguous supplementary allele",
            )
            pair = ((r.chrom, r.pos, r.ref, r.alts[0]), next(iter(r.filter)))
            require(
                pair not in result and pair[1] in {"Reference", "Germline"},
                "invalid supplement",
            )
            result.add(pair)
    return result


def profile(rows):
    return dict(Counter(label for _, label in rows))


def compare(selector, main, sources):
    calls = selector.load_callers(sources)
    candidate = selector.select(HISTORICAL, main, calls, 8494, 8494)
    return set(candidate["full"]), set(candidate["sampled"])


def run(args):
    base = args.data / "dataset_v4"
    plan = json.loads(read_checked(args.data / "dataset_v4_1/selection.json", ROSTER))
    sample = HISTORICAL
    require(
        sample in plan["arms"]["all"] and sample not in plan["valid"] + plan["test"],
        "outside training",
    )
    rows = csv.DictReader(
        read_checked(args.manifest, MANIFEST).decode().splitlines(), delimiter="\t"
    )
    (row,) = [r for r in rows if r["sample_id"] == sample]
    read_checked(args.selector, SELECTOR)
    spec = importlib.util.spec_from_file_location("uniform_v4", args.selector)
    selector = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(selector)
    sources = [Path(row[k]) for k in selector.CALLERS]
    primary = args.data / "main" / f"{sample}.main.vcf.gz"
    main = selector.load_main(primary)
    full, sampled = compare(selector, main, sources)
    reference = [
        base / f"supplement_{kind}" / f"{sample}.supplement.vcf.gz"
        for kind in ("full", "sampled")
    ]
    for path, before in zip(reference, (full, sampled), strict=True):
        require(labels(path) == before, "historical v4 replay mismatch")
    final = base / "supplement_final" / f"{sample}.labels.vcf.gz"
    kept = labels(final)
    require(kept <= sampled, "historical nesting")
    projected = []
    for caller, src in zip(selector.CALLERS, sources, strict=True):
        dest = args.out / (caller + ".vcf.gz")
        require(not dest.exists(), "use a fresh job directory")
        tumor_copy(src, dest, caller.removeprefix("caller_dna_"), "4060")
        projected.append(dest)
    new, subset = compare(selector, main, projected)
    report = {
        "schema": "gc.columns.1",
        "training_sample": sample,
        "selection": ROSTER,
        "selector": SELECTOR,
        "manifest": MANIFEST,
        "sources": {s.name: digest(s) for s in [*sources, primary, *reference, final]},
        "main": len(main),
        "full": profile(full),
        "sampled": profile(sampled),
        "final": profile(kept),
        "tumor_only_full": profile(new),
        "tumor_only_sampled": profile(subset),
        "lost_before_cap": profile(full - new),
        "gained_before_cap": profile(new - full),
        "final_outside_tumor_only_pool": profile(kept - new),
        "final_displaced_by_cap": profile((kept & new) - subset),
        "fit_allowed": False,
    }
    print(write(args.out / "columns.json", encode(report)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("data", "manifest", "selector", "out"):
        parser.add_argument("--" + field, type=Path, required=True)
    run(parser.parse_args())
