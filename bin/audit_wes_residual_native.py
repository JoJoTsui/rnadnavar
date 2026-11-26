#!/usr/bin/env python3
"""Find original native DeepSomatic evidence for caller-missing WES candidates."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import polars as pl

from audit_wes_reference_opportunity import checked, digest, read

KEY = ["chrom", "pos", "ref", "alt"]
NATIVE_LABEL = {"RefCall": "Reference", "GERMLINE": "Germline", "PASS": "Somatic"}


def route(filters, at_anchor):
    if not filters:
        return "other_allele_at_anchor" if at_anchor else "no_native_anchor"
    if len(filters) != 1:
        return "conflicting_exact_filters"
    state, = filters
    return f"exact_{NATIVE_LABEL[state]}" if state in NATIVE_LABEL else "exact_other_filter"


def examine(sample, entry, source, args, scratch):
    ledger = checked(args.ledger.parent / entry["path"], entry["sha256"])
    frame = pl.read_parquet(ledger).filter(
        pl.col("weak_target").is_null() & pl.col("native_caller_filter").is_null()
    ).select("sample_id", *KEY, "kind", "decision_reason")
    if len(frame) and frame["sample_id"].unique().to_list() != [sample]:
        raise ValueError(f"Wrong sample in candidate ledger: {sample}")
    wanted = {tuple(row) for row in frame.select(KEY).iter_rows()}
    if len(wanted) != len(frame):
        raise ValueError(f"Nonunique residual keys: {sample}")
    anchors = {(key[0], key[1]) for key in wanted}
    native = checked(Path(source["ds_input"]), source["vcf_hashes"][1])
    targets = scratch / f"{sample}.sites.tsv"
    result = scratch / f"{sample}.native.tsv"
    seen = set()
    matches = defaultdict(set)
    if wanted:
        targets.write_text("".join(f"{chrom}\t{pos}\n" for chrom, pos in sorted(anchors)))
        with result.open("w") as output:
            subprocess.run(
                [str(args.bcftools), "query", "-T", str(targets), "-f",
                 "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n", str(native)],
                check=True, stdout=output,
            )
        with result.open() as output:
            for line in output:
                chrom, pos, ref, alt, status = line.rstrip("\n").split("\t")
                start = chrom, int(pos)
                if start not in anchors:
                    raise ValueError(f"Unexpected target coordinate: {sample}")
                seen.add(start)
                # Native receipt binds decomposed, normalized VCFs. A grouped
                # ALT has no unambiguous allele-specific class for this audit.
                key = (*start, ref, alt)
                if key in wanted:
                    matches[key].add(status)
    statuses = []
    source_filters = []
    for key in frame.select(KEY).iter_rows():
        exact = matches.get(key, set())
        statuses.append(route(exact, key[:2] in seen))
        source_filters.append(sorted(exact))
    frame = frame.with_columns(pl.Series("native_status", statuses, dtype=pl.String),
                               pl.Series("original_native_filters", source_filters, dtype=pl.List(pl.String)))
    output = scratch / f"{sample}.parquet"
    frame.write_parquet(output)
    return {"sample": sample, "rows": len(frame), "path": output.name, "sha256": digest(output),
            "original_deepsomatic_sha256": source["vcf_hashes"][1],
            "by_kind_and_status": {f"{kind}:{status}": count for kind, status, count in
                                   frame.group_by("kind", "native_status").len().iter_rows()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ledger", "roster", "bcftools", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--roster-sha256", required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.output.exists() or args.workers < 1:
        raise ValueError("Require a fresh output and positive worker count")
    ledger = read(args.ledger)
    roster = read(checked(args.roster, args.roster_sha256))
    sources = {row["canonical_alias"]: row for row in roster["samples"]}
    if set(ledger["sample_ledgers"]) != set(sources) or len(sources) != len(roster["samples"]):
        raise ValueError("Residual ledger and original native source rosters differ")
    with TemporaryDirectory(prefix=".native-audit-", dir=args.output.parent) as temporary:
        scratch = Path(temporary)
        root = scratch / "bundle"
        root.mkdir(mode=0o700)
        entries = []
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            jobs = [pool.submit(examine, sample, entry, sources[sample], args, scratch)
                    for sample, entry in sorted(ledger["sample_ledgers"].items())]
            for job in jobs:
                entry = job.result()
                (scratch / entry["path"]).replace(root / entry["path"])
                entries.append(entry)
                print(entry["sample"], entry["rows"], flush=True)
        combined = Counter()
        for entry in entries:
            combined.update(entry["by_kind_and_status"])
        expected = ledger["unresolved_by_native_caller_filter"]["absent"]
        if sum(combined.values()) != expected:
            raise ValueError("Residual total differs from frozen unknown count")
        manifest = {"status": "COMPLETE_NATIVE_RESIDUAL_AUDIT", "rows": expected,
                    "samples": len(entries), "new_training_targets": 0,
                    "candidate_ledger_sha256": digest(args.ledger), "roster_sha256": args.roster_sha256,
                    "bcftools_version": subprocess.check_output([str(args.bcftools), "--version"],
                                                                 text=True).splitlines()[0],
                    "coordinate_convention": "normalized exact 1-based allele",
                    "reference": ledger["reference"], "by_kind_and_status": combined,
                    "source_sha256": digest(Path(__file__)), "samples_scanned": entries}
        (root / "native-residual-audit.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        root.rename(args.output)


if __name__ == "__main__":
    main()
