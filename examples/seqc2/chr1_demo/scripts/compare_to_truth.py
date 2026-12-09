#!/usr/bin/env python3
"""Compare the demo's final somatic VCF against the SEQC2 truth set.

The call VCF is the pipeline's filtered/consensus/rescue output.  Only records
whose FILTER contains ``Somatic`` are scored.  Both sides are normalized
(split multiallelic, left-aligned against the demo reference) and restricted to
the SEQC2 high-confidence regions before matching on CHROM/POS/REF/ALT.

Usage:
    python3 scripts/compare_to_truth.py \
        --calls results/run/rescue/.../sample.filtered.vcf.gz \
        --truth reference/truth/SEQC2_truth_somatic.chr1_1M_1.5M.vcf.gz \
        --hc-bed reference/truth/High-Confidence_Regions.chr1_1M_1.5M.bed \
        --fasta reference/chr1.fa \
        --out results/run/comparison
"""

import argparse
import gzip
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path


def run(cmd):
    subprocess.run(cmd, check=True)


def read_vcf_records(path):
    """Yield (chrom, pos, ref, alt, filter) records, gzip or plain."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            yield fields[0], int(fields[1]), fields[3], fields[4], fields[6]


def write_tsv(records, path):
    with open(path, "w") as out:
        out.writelines(f"{chrom}\t{pos}\t{ref}\t{alt}\n" for chrom, pos, ref, alt, _flt in records)


def fmt(value):
    return None if value is None else round(value, 4)


def normalize(src, dst, fasta, hc_bed, keep_somatic):
    """Select Somatic records (optional), mask to HC, then split multiallelics and left-align.

    BED restriction happens before normalization on purpose: an allele whose
    original REF span is inside the high-confidence region stays eligible even
    if left-alignment shifts it across the boundary.
    """
    selected = dst.with_suffix(".selected.vcf.gz")
    masked = dst.with_suffix(".hc.vcf.gz")
    if keep_somatic:
        run(["bcftools", "view", "-i", 'FILTER~"Somatic"', "-Oz", "-o", str(selected), str(src)])
    else:
        run(["bcftools", "view", "-Oz", "-o", str(selected), str(src)])
    run(["bcftools", "view", "-T", str(hc_bed), "-Oz", "-o", str(masked), str(selected)])
    run(["bcftools", "norm", "-f", str(fasta), "-m", "-any", "-Oz", "-o", str(dst), str(masked)])
    run(["tabix", "-f", "-p", "vcf", str(dst)])
    selected.unlink(missing_ok=True)
    masked.unlink(missing_ok=True)


def type_of(ref, alt):
    return "snv" if len(ref) == 1 and len(alt) == 1 else "indel"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--hc-bed", required=True, dest="hc_bed")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    calls_norm = out / "calls.norm.vcf.gz"
    truth_norm = out / "truth.norm.vcf.gz"
    normalize(Path(args.calls), calls_norm, args.fasta, args.hc_bed, keep_somatic=True)
    normalize(Path(args.truth), truth_norm, args.fasta, args.hc_bed, keep_somatic=False)

    calls = list(read_vcf_records(calls_norm))
    truth = list(read_vcf_records(truth_norm))
    write_tsv(calls, out / "calls.tsv")
    write_tsv(truth, out / "truth.tsv")

    call_keys = {(c, p, r, a) for c, p, r, a, _ in calls}
    truth_keys = {(c, p, r, a) for c, p, r, a, _ in truth}

    tp = call_keys & truth_keys
    fp = call_keys - truth_keys
    fn = truth_keys - call_keys

    metrics = {}
    for label, keys in (("tp", tp), ("fp", fp), ("fn", fn)):
        metrics[label] = Counter(type_of(r, a) for _, _, r, a in keys)

    def row(kind):
        tp_n = metrics["tp"][kind]
        fp_n = metrics["fp"][kind]
        fn_n = metrics["fn"][kind]
        precision = tp_n / (tp_n + fp_n) if tp_n + fp_n else None
        recall = tp_n / (tp_n + fn_n) if tp_n + fn_n else None
        if precision is not None and recall is not None and precision + recall:
            f1 = 2 * precision * recall / (precision + recall)
        else:
            f1 = None
        return {"tp": tp_n, "fp": fp_n, "fn": fn_n, "precision": fmt(precision),
                "recall": fmt(recall), "f1": fmt(f1)}

    summary = {kind: row(kind) for kind in ("snv", "indel")}
    all_tp = summary["snv"]["tp"] + summary["indel"]["tp"]
    all_fp = summary["snv"]["fp"] + summary["indel"]["fp"]
    all_fn = summary["snv"]["fn"] + summary["indel"]["fn"]
    precision = all_tp / (all_tp + all_fp) if all_tp + all_fp else None
    recall = all_tp / (all_tp + all_fn) if all_tp + all_fn else None
    f1 = 2 * precision * recall / (precision + recall) if precision and recall else None
    summary["all"] = {"tp": all_tp, "fp": all_fp, "fn": all_fn, "precision": fmt(precision),
                      "recall": fmt(recall), "f1": fmt(f1)}

    report = {
        "calls": str(args.calls),
        "truth": str(args.truth),
        "hc_bed": str(args.hc_bed),
        "metrics": summary,
    }
    (out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")

    def cell(value):
        return "n/a" if value is None else f"{value:.4f}"

    lines = ["| type | TP | FP | FN | precision | recall | F1 |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for kind in ("snv", "indel", "all"):
        m = summary[kind]
        lines.append(f"| {kind} | {m['tp']} | {m['fp']} | {m['fn']} | {cell(m['precision'])} | {cell(m['recall'])} | {cell(m['f1'])} |")
    table = "\n".join(lines)
    (out / "comparison.md").write_text(table + "\n")
    print(table)


if __name__ == "__main__":
    sys.exit(main())
