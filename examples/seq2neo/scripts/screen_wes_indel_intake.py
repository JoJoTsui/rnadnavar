"""Collect paired DNA haplotype evidence for staged, masked WES indels."""

import argparse
import json
import platform
from collections import Counter, defaultdict
from pathlib import Path

import polars as pl
import pysam

import indel_cigar_anchors
import indel_haplotype_evidence
import review_wes_alt2_templates
from indel_haplotype_evidence import iter_window_haplotypes, make_window, summarize_haplotypes
from audit_wes_alt2_evidence import write_json
from replay_wes_alt2_inventory import sha256

ALLELE_COLS = ("normalized_chrom", "normalized_pos", "normalized_ref", "normalized_alt")
HELDOUT = ("chr1", "chr21", "chr22")


def file_identity(path):
    info = Path(path).stat()
    return [info.st_ino, info.st_size, info.st_mtime_ns]


def verify_source(source):
    if (file_identity(source["bam"]) != source["stat"]
        or file_identity(source["index"]) != source["index_stat"]
        or sha256(Path(source["index"])) != source["index_sha256"]):
        raise ValueError("BAM or index differs from the bound source")


def verify_reference(path, receipt):
    if (receipt["reference"] != "GRCh38" or str(path) != receipt["fasta"]
        or file_identity(path) != receipt["stat"]
        or sha256(Path(str(path) + ".fai")) != receipt["fai_sha256"]):
        raise ValueError("reference does not match the GRCh38 preflight")


def validate(frame, alias, receipt):
    ref_len, alt_len = (pl.col(name).str.len_bytes() for name in ALLELE_COLS[2:])
    wrong_allele = frame.filter(
        (pl.col("normalized_pos") < 1) | ~pl.col("normalized_ref").str.contains(r"^[ACGT]+$")
        | ~pl.col("normalized_alt").str.contains(r"^[ACGT]+$")
        | (pl.min_horizontal(ref_len, alt_len) != 1) | (ref_len == alt_len)
        | ((alt_len > ref_len) != (pl.col("kind") == "insertion"))
    )
    required = (*ALLELE_COLS, "kind", "sample_id", "supervised_eligible")
    if (frame.height != receipt["remaining"]
            or any(frame.select(*required).null_count().row(0))
            or frame.select(pl.struct(*ALLELE_COLS).n_unique()).item() != frame.height
            or frame["supervised_eligible"].any()
            or not (frame["sample_id"] == alias).all()
            or frame["normalized_chrom"].is_in(HELDOUT).any()
            or not frame["kind"].is_in(["insertion", "deletion"]).all() or wrong_allele.height):
        raise ValueError(f"input violates sample, allele or mask contract for {alias}")


def take_sample(frame, limit):
    if limit is None or limit >= frame.height:
        return frame
    kinds = {p["kind"][0]: p for p in frame.partition_by("kind")}
    if len(kinds) == 1:
        return frame.sample(n=limit, seed=72629)
    lo, hi = sorted(kinds.values(), key=lambda p: p.height)
    share = min(lo.height, limit // 2)
    return pl.concat([lo.sample(n=share, seed=72629), hi.sample(n=limit-share, seed=72630)])


def paired_metrics(source, chroms, windows):
    verify_source(source)
    with pysam.AlignmentFile(source["bam"], index_filename=source["index"], require_index=True) as bam:
        measured = {
            (chrom, *bounds): (seqs, ambiguous)
            for chrom, requests in chroms.items()
            for bounds, seqs, ambiguous in iter_window_haplotypes(bam, chrom, requests)
        }
    verify_source(source)
    evidence = []
    for key, window in windows:
        if window is None:
            evidence.append(None)
        else:
            start, end, ref, alt = window
            seqs, ambiguous = measured[key[0], start, end]
            other = max((count for seq, count in seqs.items() if seq not in (ref, alt)), default=0)
            evidence.append(summarize_haplotypes(seqs, ambiguous, ref, alt) |
                            {"max_other_template_support": other})
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("intake", "source_catalog", "roster", "reference", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--reference-binding", type=Path, required=True)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if args.limit is not None and args.limit < 2:
        parser.error("--limit must be at least two")
    reference_receipt = json.loads(args.reference_binding.read_text())
    verify_reference(args.reference, reference_receipt)
    catalog_path = args.intake / "receipt.json"
    catalog = json.loads(catalog_path.read_text())
    fit = {r["canonical_alias"]: tuple(r["source_group"]) for r in json.loads(args.roster.read_text())["samples"]}
    sources = {r["sample_id"]: r for r in json.loads(args.source_catalog.read_text())["samples"]}
    sample = args.sample
    if (len(fit) != 44 or fit.keys() != sources.keys() or sample not in fit
            or tuple(sources[sample]["source_group"]) != fit[sample]
            or catalog["inputs_sha256"][str(args.roster)] != sha256(args.roster)):
        raise ValueError("canonical fit roster differs")
    receipt, = (r for r in catalog["samples"] if r["sample"] == sample)
    path = args.intake / f"{sample}.parquet"
    if sha256(path) != receipt["sha256"]:
        raise ValueError("indel intake content differs from receipt")
    frame = pl.read_parquet(path)
    validate(frame, sample, receipt)
    frame = take_sample(frame, args.limit).sort(*ALLELE_COLS)
    keys = list(frame.select(*ALLELE_COLS).iter_rows())
    with pysam.FastaFile(str(args.reference)) as fasta:
        windows = [(key, make_window(fasta, *key)) for key in keys]
    chroms = defaultdict(list)
    for key, window in windows:
        if window is not None:
            chroms[key[0]].append(window[:2])
    alignments = {role: sources[sample]["sources"][role] for role in ("tumor", "normal")}
    pair = {role: paired_metrics(spec, chroms, windows) for role, spec in alignments.items()}
    frame = frame.with_columns(
        pl.Series("tumor_haplotype_evidence", pair["tumor"]),
        pl.Series("normal_haplotype_evidence", pair["normal"]),
    )
    counts = defaultdict(Counter)
    for kind, t, n in zip(frame["kind"], pair["tumor"], pair["normal"], strict=True):
        tally = counts[kind]
        tally["rows"] += 1
        if t is None or n is None:
            tally["invalid_window"] += 1
            continue
        tally["tumor_exact_alt"] += t["alt"] > 0
        tally["normal_exact_alt"] += n["alt"] > 0
        tally["tumor_other_sequence"] += t["other"] > 0
        tally["no_spanning_usable_tumor_haplotype"] += t["ref"] + t["alt"] + t["other"] == 0
    verify_reference(args.reference, reference_receipt)
    args.output.mkdir(parents=True)
    result = args.output / "evidence.parquet"
    tmp = result.with_suffix(".tmp")
    frame.write_parquet(tmp, compression="zstd")
    if pl.scan_parquet(tmp).select(pl.len()).collect().item() != frame.height:
        raise ValueError("output row-count mismatch")
    tmp.replace(result)
    used = (path, catalog_path, args.source_catalog, args.roster, Path(str(args.reference) + ".fai"),
            Path(__file__), Path(indel_cigar_anchors.__file__), Path(indel_haplotype_evidence.__file__),
            Path(review_wes_alt2_templates.__file__), args.reference_binding)
    receipt_path = args.output / "receipt.tmp"
    write_json(receipt_path, {
        "sample": sample, "source_group": fit[sample], "reference": "GRCh38", "rows": frame.height,
        "available_rows": receipt["remaining"], "reference_sha256": reference_receipt["sha256"], "source_sha256": {str(p): sha256(p) for p in used},
        "output_sha256": sha256(result), "environment": {"python": platform.python_version(), "pysam": pysam.__version__,
        "polars": pl.__version__}, "counts": dict(counts), "index_evidence_provisional":
        any(source["index_status"] == "timestamp_older" for source in alignments.values()),
        "alignment_sources": alignments, "supervised_labels": 0,
    })
    receipt_path.replace(args.output / "receipt.json")
    print(sample, frame.height, dict(counts), flush=True)


if __name__ == "__main__":
    main()
