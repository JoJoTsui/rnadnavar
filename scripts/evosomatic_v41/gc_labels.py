"""Create a separate review bundle for the two GC candidates. Never emit training receipts."""

import argparse
import csv
import gzip
import json
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pysam
from gc_columns import labels, tumor_copy
from gc_handoff import CALLERS
from gc_inputs import ROSTER
from gc_panel import REFERENCE
from selection import ROOT, digest, encode, read_checked, require, write

ARCHIVE = "c21c7865e57da023838965b09334774d24f207c7aa692a4c845acd7654151cdc"
SAMPLES = ("GC01", "GC02")
COUNTER = "e62dbd8d11affa5de715cb1528994f9eee14647ecffa2247bc2687c782fee804"


def corrected_counter(archive, target):
    # Archived VCF positions are one-based. Pileup expects [first-1, last).
    source = read_checked(
        archive / "fragment_support_qc.py",
        "a05f917efdb60c09cc07ffe9f00020770afb392214b921e0b0f08ed443976450",
    )
    fixed = source.replace(
        b"bam.pileup(contig, start, end, truncate=True,",
        b"bam.pileup(contig, start - 1, end - 1, truncate=True,",
    )
    require(write(target, fixed) == COUNTER, "unexpected coordinate change")


def tumor_inputs(rows, out):
    target = out / "tumor"
    target.mkdir()
    manifest = target / "selection.tsv"
    with manifest.open("x") as f:
        fields = ["sample_id", *("caller_dna_" + k for k in CALLERS)]
        writer = csv.DictWriter(
            f, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            sample = row["sample_id"]
            projected = {"sample_id": sample}
            for caller in CALLERS:
                column = "caller_dna_" + caller
                dest = target / f"{sample}.{caller}.vcf.gz"
                tumor_copy(Path(row[column]), dest, caller, sample)
                projected[column] = str(dest)
            writer.writerow(projected)
    return manifest


def primary(sample, review, out):
    sys.path.insert(0, str(ROOT / "examples/seq2neo/scripts"))
    import build_refined_rerun_artifacts as export
    import prepare_v2_training_handoff as handoff
    import pyarrow.parquet as pq

    source = Path(review["final"])
    require(
        digest(source) == review["sha256"], "candidate changed since independent review"
    )
    evidence = out / (sample + ".parquet")
    with pq.ParquetWriter(evidence, export.SCHEMA) as writer:
        counts, _, reasons = export.stream_rows(source, sample, writer)
    expected = dict(review["counts"])
    unresolved = expected.pop("NoConsensus", 0)
    require(
        counts == expected and sum(counts.values()) + unresolved == review["records"],
        "primary export drift",
    )
    target = out / (sample + ".review.vcf.gz")
    header = pysam.VariantHeader()
    with pysam.VariantFile(source) as raw:
        for name, contig in raw.header.contigs.items():
            header.contigs.add(name, length=contig.length)
    for label in export.LABELS:
        header.filters.add(label, None, None, "Workflow-derived review class")
    header.info.add("TRAINING_ELIGIBLE", 1, "String", "Review only")
    header.info.add("THREE_CLASS_POLICY", 1, "String", "Source policy")
    excluded = Counter()
    kept = Counter()
    with pysam.VariantFile(target, "wz", header=header) as writer:
        for batch in pq.ParquetFile(evidence).iter_batches(
            batch_size=32768, use_threads=False
        ):
            mask = handoff.selection(batch)
            for row, keep in zip(batch.to_pylist(), mask.to_pylist(), strict=True):
                label = row["FILTER"]
                require(
                    row["sample_id"] == sample
                    and row["training_eligible"] is False
                    and row["THREE_CLASS_POLICY"] == "separated_three_class_v2",
                    "primary provenance",
                )
                if not keep:
                    excluded[row["review_reason"]] += 1
                    continue
                rec = writer.new_record(
                    contig=row["CHROM"],
                    start=row["POS"] - 1,
                    alleles=(row["REF"], *row["ALT"].split(",")),
                    filter=label,
                    info={
                        "TRAINING_ELIGIBLE": "NO",
                        "THREE_CLASS_POLICY": row["THREE_CLASS_POLICY"],
                    },
                )
                writer.write(rec)
                kept[label] += 1
    pysam.tabix_index(str(target), preset="vcf")
    require(
        sum(counts.values()) == sum(kept.values()) + sum(excluded.values()),
        "incomplete review",
    )
    return {
        "counts": counts,
        "unresolved": unresolved,
        "reasons": reasons,
        "kept": kept,
        "excluded": excluded,
        "source": review["sha256"],
    }


def audit(sample, out):
    def get(stage, suffix):
        return labels(out / stage / f"{sample}.{suffix}.vcf.gz")

    full = get("full", "supplement")
    sampled = get("sampled", "supplement")
    pre = get("g3", "labels")
    final = get("g7", "labels")
    require(final <= pre <= sampled <= full, "supplement nesting")
    require(
        all(label == "Germline" for _, label in sampled - pre),
        "G3 changed another class",
    )
    sites = set()
    dropped = set()
    non_snv = 0
    with gzip.open(out / "qc" / (sample + ".tumor_dna.tsv.gz"), "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pair = (
                (row["chrom"], int(row["pos"]), row["ref"], row["alt"]),
                row["label"],
            )
            require(pair not in sites, "duplicate fragment evidence")
            sites.add(pair)
            if row["label"] == "Reference" and int(row["alt_fragments"]) >= 2:
                dropped.add(pair)
            elif row["label"] == "Reference" and (
                len(row["ref"]) != 1 or len(row["alt"]) != 1
            ):
                non_snv += 1
    require(pre == sites and final == pre - dropped, "missing or incorrect G7 evidence")
    return {
        "full": len(full),
        "sampled": len(sampled),
        "zero_normal": len(sampled - pre),
        "before_g7": len(pre),
        "excluded_multi_fragment": len(dropped),
        "final": len(final),
        "reference_non_snv_unresolved": non_snv,
        "independent_negatives": 0,
    }


def supplement(archive, rows, out, reference):
    read_checked(archive.parent / "v4.sha256", ARCHIVE)
    subprocess.run(
        ["sha256sum", "--quiet", "--strict", "-c", archive.parent / "v4.sha256"],
        cwd=archive,
        check=True,
    )
    workers = min(2, int(os.environ["JOB_CPUS"]))
    counter = out / "fragment_support_qc.py"
    corrected_counter(archive, counter)
    manifest = tumor_inputs(rows, out)

    def run(tool, *args):
        script = counter if tool == "fragment_support_qc" else archive / (tool + ".py")
        subprocess.run(
            [sys.executable, "-B", script, *map(str, args)],
            check=True,
        )

    ids = ",".join(SAMPLES)
    run(
        "select_supplement_uniform",
        "--manifest",
        manifest,
        "--vcf-dir",
        out / "main",
        "--vcf-template",
        "{sample}.review.vcf.gz",
        "--full-dir",
        out / "full",
        "--sampled-dir",
        out / "sampled",
        "--cap",
        8494,
        "--germline-cap",
        8494,
        "--samples",
        ids,
    )
    (out / "qc").mkdir()
    for row in rows:
        sample = row["sample_id"]
        pre = out / "g3" / (sample + ".labels.vcf.gz")
        run(
            "filter_zero_coverage_germline",
            "--vcf",
            out / "sampled" / (sample + ".supplement.vcf.gz"),
            "--bam",
            row["bam_dn"],
            "--output",
            pre,
        )
        run(
            "fragment_support_qc",
            "--vcf",
            pre,
            "--bam",
            row["bam_dt"],
            "--sample-id",
            sample,
            "--output",
            out / "qc" / (sample + ".tumor_dna.tsv.gz"),
        )
    run(
        "apply_fragment_gate",
        "--supplement-dir",
        out / "g3",
        "--qc-dir",
        out / "qc",
        "--output-dir",
        out / "g7",
        "--workers",
        workers,
    )
    stats = {s: audit(s, out) for s in SAMPLES}
    union = out / "review_union"
    run(
        "build_unified_candidate_vcf",
        "--review-vcf-dir",
        out / "main",
        "--labels-vcf-dir",
        out / "g7",
        "--samples",
        ids,
        "--output-dir",
        union,
        "--workers",
        workers,
    )
    index = union / "unified_manifest.json"
    run(
        "validate_unified_candidate_vcf",
        "--manifest",
        index,
        "--reference",
        reference,
        "--output",
        union / "validation_report.json",
        "--workers",
        workers,
    )
    result = json.loads((union / "validation_report.json").read_bytes())
    require(
        result["passed"] == result["samples"] == 2 and result["failed"] == 0,
        "validation failed",
    )
    items = json.loads(index.read_bytes())["samples"]
    require(sorted(i["sample_id"] for i in items) == list(SAMPLES), "incomplete union")
    for row in items:
        s = row["sample_id"]
        require(
            row["conflicts"] == 0
            and row["labels_records"] == stats[s]["final"]
            and row["unified_records"] == row["review_records"] + row["labels_records"],
            "union mismatch",
        )
    return stats


def duplicate_overlap(source, reports, out):
    """Keep the original review labels and flag any matching RNA disputes."""
    summary = {}
    for sample in SAMPLES:
        sites = set()
        for name, report in reports.items():
            if not name.startswith(sample + "RT"):
                continue
            path = source / "quarantine" / report["rows"]
            raw = read_checked(path, report["excluded"])
            records = Counter()
            for line in raw.decode().splitlines():
                chrom, pos, _, ref, alt, *_ = line.split("\t")
                records[chrom, int(pos), ref, alt] += 1
            counts = report["counts"]
            require(
                len(records) == counts["repeated"]
                and all(n >= 2 for n in records.values())
                and sum(records.values()) == counts["excluded"]
                and counts["retained"] + counts["excluded"] == counts["records"],
                "RNA quarantine accounting",
            )
            sites.update(records)
        hits = Counter()
        with pysam.VariantFile(
            out / "review_union" / (sample + ".unified.vcf.gz")
        ) as vcf:
            for row in vcf:
                if any((row.chrom, row.pos, row.ref, alt) in sites for alt in row.alts):
                    hits.update(row.filter.keys())
        table = "".join("\t".join(map(str, key)) + "\n" for key in sorted(sites))
        write(
            out / (sample + ".unresolved.tsv"),
            ("chrom\tpos\tref\talt\n" + table).encode(),
        )
        summary[sample] = {"unique_alleles": len(sites), "review_overlap": dict(hits)}
    return summary


def run(args):
    source = args.source
    handoff = json.loads(read_checked(source / "handoff.json", args.pin))
    manifest = source / "inputs.tsv"
    rows = list(
        csv.DictReader(
            read_checked(manifest, handoff["inputs"]).decode().splitlines(),
            delimiter="\t",
        )
    )
    config = json.loads(read_checked(source / "pilot.json", handoff["config"]))
    reference = Path(config["fasta"])
    require(
        [r["sample_id"] for r in rows] == list(SAMPLES)
        and handoff["roster"] == ROSTER
        and digest(reference) == REFERENCE
        and handoff["fit_allowed"] is False,
        "handoff changed",
    )
    review_path = source / "review/review.json"
    review = json.loads(review_path.read_bytes())
    require(
        review["status"] == "candidate_execution_review_pass"
        and review["training_approved"] is False
        and review["identity"]["manifest"] == handoff["inputs"]
        and set(review["samples"]) == set(SAMPLES),
        "incomplete primary review",
    )
    out = args.out
    out.mkdir()
    (out / "main").mkdir()
    main = {}
    for s in SAMPLES:
        evidence = review["samples"][s]
        state = json.loads(
            read_checked(Path(evidence["completion"]), evidence["completion_sha256"])
        )
        require(
            all(digest(Path(k)) == v for k, v in state["source_hashes"].items()),
            "changed caller input",
        )
        main[s] = primary(s, evidence["stages"]["rescue"], out / "main")
    stats = supplement(args.archive, rows, out, reference)
    record = {
        "schema": "gc.candidates.1",
        "handoff": args.pin,
        "review": digest(review_path),
        "primary": main,
        "supplement": stats,
        "rna_quarantine": handoff["quarantine"],
        "unresolved_rna": duplicate_overlap(source, handoff["quarantine"], out),
        "archive": ARCHIVE,
        "fragment_counter": COUNTER,
        "selector_columns": "explicit_tumor_only",
        "reference": REFERENCE,
        "fit_allowed": False,
        "training_inputs": [],
        "uncertainty": [
            "historical_selection_differs",
            "non_snv_fragment_support",
            "weak_labels",
            "repeated_rna_alleles",
        ],
    }
    write(out / "candidates.json", encode(record))
    inventory = "".join(
        f"{digest(f)}  {f.relative_to(out)}\n"
        for f in sorted(out.rglob("*"))
        if f.is_file()
    )
    print(write(out / "SHA256SUMS", inventory.encode()), flush=True)
    subprocess.run(
        ["sha256sum", "--strict", "--quiet", "-c", "SHA256SUMS"], cwd=out, check=True
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "archive", "out"):
        parser.add_argument("--" + k, type=Path, required=True)
    parser.add_argument("--pin", required=True)
    run(parser.parse_args())
