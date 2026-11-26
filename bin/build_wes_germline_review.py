"""Prepare exact-allele Germline decisions for independent release review."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path

import polars as pl
import pysam

import apply_three_class_labels
import resolve_wes_training_label
import wes_germline_label_evidence

from resolve_wes_training_label import resolve_training_label
from wes_germline_label_evidence import germline_evidence_reason


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(path.read_text())


def bind(path, expected, pins):
    actual = sha(path)
    if actual != expected:
        raise ValueError(f"Receipt mismatch for {path}")
    pins[str(path)] = actual
    return read(path) if path.suffix == ".json" else path


def key(record, alt):
    return (record.chrom, record.pos, record.ref, alt)


def snv_counts(row):
    return {field: row[field] for field in (
        "normal_depth", "normal_ref", "normal_alt", "normal_alt_orientations",
        "tumor_depth", "tumor_alt")}


def indel_counts(row):
    normal, tumor = row["normal"], row["tumor"]
    return dict(normal_depth=sum(normal.values()), normal_ref=normal["ref"],
                normal_alt=normal["alt"], normal_alt_orientations=row["normal_alt_orientations"],
                tumor_depth=sum(tumor.values()), tumor_alt=tumor["alt"])


def verify_alignments(receipt, recipe, pins):
    for role in ("normal", "tumor"):
        saved = receipt[role]
        source = recipe[f"{role}_dna"]
        bam = Path(saved["bam"])
        state = bam.stat()
        triplet = [state.st_ino, state.st_size, state.st_mtime_ns]
        frozen = [source["stat"][name] for name in ("inode", "size", "mtime_ns")]
        if (bam.resolve() != Path(source["resolved_path"]).resolve() or
                triplet != saved["stat"] or triplet != frozen or
                saved["index_status"] != "previously_verified"):
            raise ValueError(f"Unexpected {role} alignment binding")
        bind(Path(saved["index"]), saved["index_sha256"], pins)


def load_population(path, wanted):
    values = {}
    duplicates = set()
    with pysam.VariantFile(str(path)) as source:
        for record in source:
            if len(record.ref) != 1:
                continue
            matches = [(i, k) for i, alt in enumerate(record.alts or ())
                       if (k := key(record, alt)) in wanted]
            if not matches:
                continue
            info = dict(record.info)
            af = info.get("GNOMAD_AF")
            af = af if isinstance(af, tuple) else (af,)
            for i, allele in matches:
                if allele in values:
                    duplicates.add(allele)
                values[allele] = (af[i] if len(af) == len(record.alts) else None,
                                  info.get("THREE_CLASS_BASELINE_FILTER"),
                                  info.get("THREE_CLASS_NATIVE_FILTER"))
    for allele in duplicates:
        values[allele] = (None, None, None)
    return values


def prepare_sample(args, scope, stage, source_hash, snv_file, receipt, orientation,
                   orientation_scope, indel_sources, protected, held_out, reference_hash):
    pins = {}
    sample = scope["canonical_alias"]
    root = args.cohort.parent
    source_path = root / "candidate-inputs" / f"{sample}.json"
    source = bind(source_path, source_hash, pins)
    if source_hash != stage["candidate_input_sha256"] or sample != source["sample_id"]:
        raise ValueError(f"Candidate and stage receipts disagree for {sample}")
    if source["canonical_source_group"] != scope["source_group"]:
        raise ValueError(f"Canonical source group disagrees for {sample}")
    vcf = bind(Path(source["sample"]["vcf"]), source["vcf_sha256"], pins)
    bind(Path(str(vcf) + ".tbi"), source["index_sha256"], pins)
    manifest = bind(Path(stage["stage"]) / "unlabeled_stage.json",
                    stage["stage_manifest_sha256"], pins)
    recipe = manifest["recipe"]["inputs"]
    if (manifest["status"] != "COMPLETE" or manifest["recipe"]["sample_id"] != sample or
            source["candidate_count"] != stage["sites"] or stage["sites"] != manifest["sites"] or
            recipe["vcf"]["sha256"] != source["vcf_sha256"] or
            recipe["fasta"]["sha256"] != reference_hash):
        raise ValueError(f"Invalid tensor stage for {sample}")
    verify_alignments(receipt["alignments"], recipe, pins)
    snv = bind(snv_file, receipt["sha256"], pins)
    archived = bind(Path(scope["candidate_vcf"]), scope["vcf_hashes"][0], pins)
    with pysam.VariantFile(str(vcf)) as stream:
        staged = set()
        for record in stream:
            if len(record.alts or ()) != 1:
                raise ValueError(f"Unexpected multiallelic staged candidate for {sample}")
            staged.add(key(record, record.alts[0]))
    if len(staged) != manifest["sites"] or any(a[0] in held_out for a in staged):
        raise ValueError(f"Invalid candidate membership for {sample}")
    frame = pl.read_parquet(snv)
    if (set(frame["sample_id"]) != {sample}
            or any(frame[name].dtype != pl.Boolean or frame[name].null_count() or frame[name].any()
                   for name in ("index_evidence_provisional", "supervised_eligible"))):
        raise ValueError(f"Invalid template evidence for {sample}")
    fields = ("chrom", "pos", "ref", "alt")
    rows = {}
    record_counts = Counter()
    for record in frame.iter_rows(named=True):
        allele = tuple(record[f] for f in fields)
        if allele not in staged:
            continue
        if len(allele[2]) != 1 or len(allele[3]) != 1:
            raise ValueError(f"Invalid SNV shape for {sample}")
        counts = snv_counts(record)
        screen = germline_evidence_reason(**counts, population_af=1.0)
        if screen == "supported":
            if allele in rows:
                raise ValueError(f"Duplicate SNV nomination for {sample}")
            rows[allele] = counts
        else:
            record_counts["SNV", screen] += 1
    population = load_population(archived, rows)
    results = []

    def consider(allele, kind, counts, af, baseline, native):
        code = germline_evidence_reason(**counts, population_af=af)
        record_counts[kind, code] += 1
        if code != "supported":
            return
        decision = resolve_training_label(
            baseline=baseline, native=native, conflict=allele in protected)
        if (decision["original_nomination"] not in ("NoConsensus", "Germline")
                or decision["reason"] == "class_or_evidence_conflict"):
            record_counts[kind, "archived_class_conflict"] += 1
            return
        record_counts[kind, "pending_constitutional_review"] += 1
        if decision["target"] is None:
            results.append({"sample": sample, "allele": allele, "kind": kind, "proposed_class": "Germline",
                            "approval": "pending_independent_audit", "population_af": af,
                            "template_counts": counts})

    for allele, counts in rows.items():
        consider(allele, "SNV", counts, *population.get(allele, (None, None, None)))
    if orientation_scope is not None:
        verify_alignments(indel_sources, recipe, pins)
        path = orientation.parent / "orientation-pass" / f"{sample}.json"
        evidence = read(path)
        if {k: v for k, v in evidence.items() if k != "rows"} != orientation_scope:
            raise ValueError(f"Orientation receipt mismatch for {sample}")
        pins[str(path)] = sha(path)
        linkage = bind(Path(evidence["source"]), evidence["source_sha256"], pins)
        if linkage["provisional"]:
            raise ValueError(f"Provisional indel evidence for {sample}")
        indel_path = bind(Path(linkage["path"]), linkage["sha256"], pins)
        haplotypes = {}
        for row in pl.read_parquet(indel_path).iter_rows(named=True):
            allele = tuple(row[f"normalized_{field}"] for field in fields)
            if allele in haplotypes:
                raise ValueError(f"Duplicate normalized indel evidence for {sample}")
            haplotypes[allele] = row
        seen = set()
        for row in evidence["rows"]:
            allele = tuple(row["key"])
            if allele in seen or row["sample_id"] != sample:
                raise ValueError(f"Invalid indel evidence for {sample}")
            seen.add(allele)
            raw = haplotypes.get(allele)
            if (raw is None or raw["kind"] != row["kind"] or raw["population_af"] != row["population_af"]
                    or any(row[role][obs] != raw[f"{role}_haplotype_evidence"][obs]
                           for role in ("normal", "tumor") for obs in ("ref", "alt", "other", "ambiguous"))):
                raise ValueError(f"Indel row differs from bound evidence for {sample}")
            ref, alt = allele[2:]
            kind = "insertion" if len(alt) > len(ref) else "deletion" if len(alt) < len(ref) else None
            if kind is None or kind != row["kind"]:
                raise ValueError(f"Inconsistent indel type for {sample}")
            if allele in staged:
                consider(allele, kind, indel_counts(row), row["population_af"], None, None)
        if seen != haplotypes.keys():
            raise ValueError(f"Incomplete orientation replay for {sample}")
    counts = {f"{kind}:{reason}": value for (kind, reason), value in sorted(record_counts.items())}
    sample_file = args.output / f"{sample}.json"
    tmp = sample_file.with_suffix(".partial")
    tmp.write_text(json.dumps({"sample": sample, "counts": counts, "rows": results,
                               "source_sha256": pins}, sort_keys=True) + "\n")
    tmp.replace(sample_file)
    print(sample, len(results), flush=True)
    return sample, len(results), sha(sample_file), Counter(row["kind"] for row in results)


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cohort", "catalog", "protected", "census", "bulk", "orientation", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    args.output.mkdir()
    pins = {}
    catalog = read(args.catalog)
    cohort = read(args.cohort)
    intake = catalog["supplement_candidate_cohort"]
    source_path = Path(intake["path"])
    intake_ledger = bind(source_path, cohort["candidate_cohort_sha256"], pins)
    if (intake["sha256"] != cohort["candidate_cohort_sha256"] or cohort["status"] != "COMPLETE"
            or intake["sites"] != cohort["total_sites"] or intake["samples"] != cohort["samples"]):
        raise ValueError("Catalog and completed cohort differ")
    roster_path = Path(intake["roster"]["path"])
    roster = bind(roster_path, intake["roster"]["sha256"], pins)["samples"]
    frozen = catalog["frozen_training_cohort"]
    frozen_path = Path(frozen["path"])
    if intake_ledger["source_sha256"].get(str(frozen_path)) != frozen["sha256"]:
        raise ValueError("Frozen cohort differs from novelty ledger")
    bind(frozen_path, frozen["sha256"], pins)
    aliases = [alias for row in roster for alias in row["source_group"]]
    if len(set(aliases)) != len(aliases):
        raise ValueError("Canonical source groups overlap")
    ref_binding = [Path(path) for path in intake_ledger["source_sha256"]
                   if Path(path).name == "reference-binding.json"]
    ref_path, = ref_binding
    reference_hash = bind(ref_path, intake_ledger["source_sha256"][str(ref_path)], pins)["sha256"]
    archive = read(args.protected)
    census = read(args.census)
    for path in (source_path, roster_path):
        if census["inputs_sha256"].get(str(path)) != pins[str(path)]:
            raise ValueError("Census input binding differs")
    archive_sources = archive["sources_sha256"]
    roster_sources = {row["canonical_alias"]: row for row in roster}
    protected = {}
    for row in archive["rows"]:
        sample = row["sample"]
        if row["class"] != ["Somatic"]:
            raise ValueError("Unexpected archived protected class")
        scope = roster_sources[sample]
        archived = Path(scope["candidate_vcf"])
        if archive_sources.get(str(archived)) != scope["vcf_hashes"][0]:
            raise ValueError("Protected-call source differs from census")
        if str(archived) not in pins:
            bind(archived, scope["vcf_hashes"][0], pins)
        chrom, start, ref, alt = row["raw"]
        with pysam.VariantFile(str(archived)) as stream:
            exact = [r for r in stream.fetch(chrom, start, start + 1)
                     if r.start == start and r.ref == ref and alt in (r.alts or ())]
        if len(exact) != 1 or list(exact[0].filter) != ["Somatic"]:
            raise ValueError("Protected call differs from the archived Somatic allele")
        chrom, start, ref, alt = row["key"]
        protected.setdefault(sample, set()).add((chrom, start + 1, ref, alt))
    if set(census["samples"]) != roster_sources.keys():
        raise ValueError("Census and canonical roster differ")
    for sample, record in census["samples"].items():
        if (len(protected.get(sample, ())) !=
                sum(n for name, n in record["counts"].items() if name.endswith(":Somatic"))):
            raise ValueError("Protected alleles differ from release census")
    stages = {row["sample"]: row for row in cohort["stages"]}
    held_out = set(catalog["training_split"]["valid"] + catalog["training_split"]["test"])
    orientation = read(args.orientation)
    orientation_groups = {row["sample"]: row for row in orientation["samples"]}
    source_file, = [Path(path) for path in orientation["source_sha256"]
                    if Path(path).name == "all44-screen.json"]
    sources = {row["sample_id"]: row["sources"] for row in
               bind(source_file, orientation["source_sha256"][str(source_file)], pins)["samples"]}
    input_dirs = [args.bulk / "snv-first", args.bulk / "snv-verified-batch"]
    input_dirs.extend(path.parent for path in sorted((args.bulk / "remote-cohort").glob("*/receipt.json")))
    inputs = {}
    for directory in input_dirs:
        path = directory / "receipt.json"
        pins[str(path)] = sha(path)
        for row in read(path)["samples"]:
            sample = row["canonical_sample"]
            if sample in inputs:
                raise ValueError("Repeated sample across evidence receipts")
            inputs[sample] = directory / f"{sample}.parquet", row
    if any(type(row["index_evidence_provisional"]) is not bool for _, row in inputs.values()):
        raise ValueError("Missing index-provenance state")
    if set(inputs) != set(stages) or set(stages) != {row["canonical_alias"] for row in roster}:
        raise ValueError("Candidate and evidence rosters disagree")
    verified = [scope for scope in roster if not inputs[scope["canonical_alias"]][1]["index_evidence_provisional"]]

    def prepare(scope):
        sample = scope["canonical_alias"]
        return prepare_sample(
            args, scope, stages[sample], intake_ledger["receipts"][sample], *inputs[sample],
            args.orientation, orientation_groups.get(sample), sources[sample],
            protected.get(sample, ()), held_out, reference_hash)

    totals = Counter()
    receipts = {}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for sample, count, digest, types in pool.map(prepare, verified):
            totals.update(types)
            receipts[sample] = {"proposed": count, "sha256": digest}
    pins.update({str(path): sha(path) for path in (
        args.catalog, args.cohort, args.protected, args.census, args.orientation, Path(__file__),
        Path(apply_three_class_labels.__file__), Path(resolve_wes_training_label.__file__),
        Path(wes_germline_label_evidence.__file__))})
    (args.output / "summary.partial").write_text(json.dumps({
        "status": "PENDING_INDEPENDENT_AUDIT", "reference": "GRCh38", "sample_receipts": receipts,
        "cohort_samples": len(stages), "types": totals, "training_labels_attached": 0,
        "index_provisional_samples": sorted(set(stages) - receipts.keys()),
        "reference_sha256": reference_hash, "pysam": pysam.__version__, "polars": pl.__version__,
        "source_sha256": pins}, indent=2, sort_keys=True) + "\n")
    (args.output / "summary.partial").replace(args.output / "summary.json")
    print(dict(totals), flush=True)


if __name__ == "__main__":
    main()
