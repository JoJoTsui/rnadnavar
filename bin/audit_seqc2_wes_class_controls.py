#!/usr/bin/env python3
"""Challenge low-support labelling rules on frozen SEQC2 LL and IL controls."""

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import hashlib
import json
import math
from pathlib import Path
import platform

import pysam

from assess_negative_label_evidence import digest, required_zero_alt_depth
from audit_wes_germline_review import observations
from audit_wes_reference_opportunity import allele_kind

SEED = "seqc2-wes-somatic-truth-controls-v1"
CAP_PER_STRATUM = 48
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}


def vaf_band(value):
    if value is None or not math.isfinite(value) or not 0 <= value <= 1:
        return "unknown"
    for limit in (0.05, 0.10, 0.20):
        if value < limit:
            return f"lt_{limit:.2f}"
    return "ge_0.20"


def select_controls(paths, contains=None):
    strata = defaultdict(dict)
    classes = {}
    for path in paths:
        with pysam.VariantFile(path) as vcf:
            for row in vcf:
                if not {"HighConf", "PASS"} <= set(row.filter) or len(row.alts or ()) != 1:
                    continue
                alt, = row.alts
                try:
                    kind = allele_kind(row.ref, alt)
                except ValueError:
                    continue
                if row.pos <= 8 or row.chrom not in AUTOSOMES:
                    continue
                key = (row.chrom, row.pos, row.ref, alt)
                if contains is not None and not contains(key):
                    continue
                cell = kind, vaf_band(row.info.get("TVAF"))
                if classes.setdefault(key, cell) != cell:
                    raise ValueError(f"Truth allele assigned conflicting strata: {key}")
                strata[cell][key] = hashlib.sha256(
                    repr((SEED, key)).encode()
                ).digest()
    if not classes:
        raise ValueError("No supported HighConf PASS control alleles")
    return {cell: sorted(strata[cell], key=strata[cell].__getitem__)[:CAP_PER_STRATUM]
            for cell in sorted(strata)}


def tally(normal, tumor):
    metrics = Counter(controls=1)
    for name, role in (("normal", normal), ("tumor", tumor)):
        if role["alt"] > 0:
            state = "focal_alt"
        elif role["depth"] == 0:
            state = "unobservable"
        elif role["ref"] == role["depth"]:
            state = "ref_only"
        else:
            state = "nonfocal_or_ambiguous"
        metrics[f"{name}_state_{state}"] = 1
    metrics["paired_observable"] = int(tumor["depth"] > 0 and normal["depth"] > 0)
    metrics["normal_zero_depth"] = int(normal["depth"] == 0)
    metrics["tumor_zero_depth"] = int(tumor["depth"] == 0)
    metrics["tumor_alt_ge_1"] = int(tumor["alt"] >= 1)
    metrics["tumor_alt_ge_2"] = int(tumor["alt"] >= 2)
    metrics["tumor_one_alt_normal_no_alt_with_depth"] = int(
        tumor["alt"] == 1 and normal["depth"] > 0 and normal["alt"] == 0
    )
    metrics["normal_observed_alt"] = int(normal["alt"] > 0)
    clean = all(role["depth"] == role["ref"] > 0 and role["alt"] == 0
                for role in (normal, tumor))
    metrics["paired_ref_only"] = int(clean)
    for limit in (0.05, 0.01):
        depth = required_zero_alt_depth(limit, 0.95)
        metrics[f"paired_ref_only_at_{limit:.2f}"] = int(
            clean and min(normal["ref"], tumor["ref"]) >= depth
        )
    return metrics


def run(reference, root):
    truth = root / "truth"
    vcfs = [truth / f"high-confidence_s{kind}_in_HC_regions_v1.2.1.vcf.gz"
            for kind in ("SNV", "INDEL")]
    panel = select_controls(vcfs)
    results = {}
    provenance = {}
    manifest = root / "WES" / "WES.md5"
    declared_md5 = {}
    for line in manifest.read_text().splitlines():
        value, member = line.split(maxsplit=1)
        declared_md5[Path(member).name] = value
    with ExitStack() as stack:
        fasta = stack.enter_context(pysam.FastaFile(str(reference)))
        for site in ("LL", "IL"):
            bams = {}
            for role in ("N", "T"):
                bam = root / "WES" / f"WES_{site}_{role}_1.bwa.dedup.bam"
                index = Path(f"{bam}.bai")
                if not index.exists():
                    index = bam.with_suffix(".bai")
                bams[role] = stack.enter_context(pysam.AlignmentFile(
                    str(bam), "rb", index_filename=str(index), require_index=True
                ))
                provenance[bam.name] = {"bytes": bam.stat().st_size,
                                        "archive_declared_md5": declared_md5[bam.name],
                                        "index_sha256": digest(index),
                                        "header_sha256": hashlib.sha256(str(bams[role].header).encode()).hexdigest()}
            for (kind, band), alleles in panel.items():
                counts = Counter()
                for allele in sorted(alleles):
                    normal, tumor = (observations(bams[role], allele, fasta) for role in ("N", "T"))
                    counts.update(tally(normal, tumor))
                if counts["controls"] != len(alleles):
                    raise ValueError(f"Incomplete control evaluation for {site}, {kind}, {band}")
                results[f"{site}:{kind}:{band}"] = counts
    return {"truth_sha256": {vcf.name: digest(vcf) for vcf in vcfs},
            "reference_fai_sha256": digest(Path(f"{reference}.fai")),
            "bam_provenance": provenance, "archive_manifest_sha256": digest(manifest),
            "bam_content_rehashed": False, "panel_seed": SEED,
            "selection": "autosomal HighConf PASS truth, allele kind and truth TVAF strata",
            "environment": {"python": platform.python_version(), "pysam": pysam.__version__},
            "panel_sha256": hashlib.sha256(repr(panel).encode()).hexdigest(),
            "distinct_truth_alleles": sum(map(len, panel.values())),
            "strata": results, "supervised_labels_attached": 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("seqc2_root", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.reference, args.seqc2_root), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
