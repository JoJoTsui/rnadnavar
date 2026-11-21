#!/usr/bin/env python3
"""Evaluate the frozen ALT2 head on full native SEQC2 FD callsets."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import tempfile
from bisect import bisect_right
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import prepare_wes_alt2_review_packet as review
import replay_wes_alt2_frozen_head as head
import replay_wes_alt2_native_il as native
from replay_wes_alt2_normal_coverage import canonical_key, read_bound

SCHEMA = "seqc2_fd_alt2_full_transfer_plan.v1"
MIN_REDUCTION_PERCENT = 20
BASES = "ACGT"


def json_bound(record):
    payload, _ = read_bound(Path(record["path"]), record)
    return json.loads(payload)


def check_file(record):
    path = Path(record["path"])
    if native.sha256(path) != record["sha256"]:
        raise ValueError(f"checksum mismatch for {path}")
    return path


class Territory:
    def __init__(self, intervals):
        merged = defaultdict(list)
        for chrom, start, stop in sorted(intervals):
            if not chrom or type(start) is not int or type(stop) is not int or start < 0 or stop <= start:
                raise ValueError(f"invalid calling or scoring interval: {chrom}:{start}-{stop}")
            entries = merged[chrom]
            if entries and start <= entries[-1][1]:
                entries[-1] = entries[-1][0], max(stop, entries[-1][1])
            else:
                entries.append((start, stop))
        self.intervals = dict(merged)
        self.starts = {chrom: tuple(start for start, _ in rows) for chrom, rows in merged.items()}
        self.bases = sum(stop - start for rows in merged.values() for start, stop in rows)

    @classmethod
    def bed(cls, path):
        with path.open(encoding="utf-8") as stream:
            return cls((chrom, int(start), int(stop)) for chrom, start, stop in
                       (line.split()[:3] for line in stream if line.strip() and not line.startswith("#")))

    @classmethod
    def windows(cls, rows):
        return cls((row["contig"], row["start"] - 1, row["end"]) for row in rows)

    def contains(self, chrom, start, stop):
        i = bisect_right(self.starts.get(chrom, ()), start) - 1
        return i >= 0 and self.intervals[chrom][i][1] >= stop


def territories(plan):
    spec = plan["territory"]
    declaration = json_bound(spec["declaration"])
    calling, scoring = (Territory.bed(check_file(spec[name + "_bed"])) for name in ("calling", "scoring"))
    if (declaration["protected_execution_permitted"] is not False
            or any(spec[name + "_bed"]["sha256"] != declaration[name + "_bed_sha256"] or
                   plan[name + "_bases"] != declaration[name + "_bases"] or
                   region.bases != plan[name + "_bases"] or not region.bases
                   for name, region in (("calling", calling), ("scoring", scoring)))
            or spec["truth_inventory"]["sha256"] != declaration["truth_inventory_sha256"]
            or spec["truth_vcf"]["sha256"] != declaration["sources"]["truth_snv"]["sha256"]
            or any(not calling.contains(chrom, start, stop)
                   for chrom, rows in scoring.intervals.items() for start, stop in rows)):
        raise ValueError("full FD territory differs from authenticated calling, scoring, or protection policy")
    return calling, scoring


def truth_sets(plan, scoring):
    spec = plan["territory"]
    inventory = json_bound(spec["truth_inventory"])
    expected = native.exact_sites(
        (r["contig"], r["position"], r["reference"], r["alternate"])
        for r in inventory["primary_occurrences"] if r["source_id"] == "snv"
    )
    truth, other = set(), set()
    with gzip.open(check_file(spec["truth_vcf"]), "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alts, _, status, *_ = line.rstrip("\n").split("\t")
            pos = int(pos)
            if len(ref) != 1 or ref not in BASES or not scoring.contains(chrom, pos - 1, pos):
                continue
            target = truth if {"PASS", "HighConf"} <= set(status.split(";")) else other
            for alt in alts.split(","):
                if len(alt) == 1 and alt in BASES and alt != ref:
                    target.add(canonical_key(chrom, pos, ref, alt))
    if not truth or truth != expected or len(truth) != inventory["primary_counts"]["snv"] or truth & other:
        raise ValueError("full FD HighConf truth and publisher tiers disagree with the inventory")
    return truth, other


def validate_roles(plan, config, mode):
    fd_roles = {(r["role"], r["data_type"]): r for r in plan["fd_roles"]}
    if (len(fd_roles) != len(plan["fd_roles"]) or set(fd_roles) !=
            {(r, k) for r in ("tumor", "normal") for k in ("bam", "bai")}
            or any(r["pair_id"] != "WES_FD_1" for r in fd_roles.values())):
        raise ValueError("expected the single verified FD DNA pair")
    samples = {r["role"]: r for r in config["samples"]}
    roles = {"normal_dna", "tumor_dna"} | ({"tumor_rna"} if mode == "dna_rna" else set())
    if (len(samples) != len(config["samples"]) or set(samples) != roles
            or config["mode"] != ("dna_rna" if mode == "dna_rna" else "dna_only")):
        raise ValueError("native mode or sample roles differ from the frozen FD design")
    for role in ("normal", "tumor"):
        sample = samples[role + "_dna"]
        for key in ("bam", "bai"):
            record = fd_roles[role, key]
            path = Path(record["path"])
            snapshot = review.file_stat(path)
            if (not Path(sample[key]).samefile(path) or snapshot["size"] != int(record["bytes"])
                    or any(snapshot[k] != record["stat"][k] for k in ("size", "mtime_ns"))):
                raise ValueError(f"frozen FD input changed for {role} {key}")
    if mode == "dna_rna":
        rna = plan["shared_rna"]
        bam = Path(rna["bam"]["path"])
        snapshot = review.file_stat(bam)
        if (not Path(samples["tumor_rna"]["bam"]).samefile(bam)
                or not Path(samples["tumor_rna"]["bai"]).samefile(check_file(rna["index"]))
                or any(snapshot[key] != rna["bam"][key] for key in ("size", "mtime_ns"))):
            raise ValueError("frozen shared HCC1395 RNA changed")


def native_mode(run_root, mode, plan, calling, scoring, bundle, index):
    record = plan["configs"][mode]
    config = json_bound(record)
    if Territory.windows(config["windows"]).intervals != calling.intervals:
        raise ValueError(f"{mode} config does not cover exactly the frozen FD calling BED")
    validate_roles(plan, config, mode)
    cap = config["execution"]["max_candidates"]
    if type(cap) is not int or cap < 1:
        raise ValueError(f"invalid frozen candidate cap for {mode}")
    mode_root = run_root / mode
    paths = SimpleNamespace(candidates=mode_root / "candidates", prepared=mode_root / "features",
                            predictions=mode_root / "predictions", calls=mode_root / "calls")
    candidate_manifest = json.loads((paths.candidates / "manifest.json").read_bytes())
    if (candidate_manifest["count"] >= cap or
            Territory.windows(candidate_manifest["coverage"]["territory"]).intervals != calling.intervals):
        raise ValueError(f"{mode} candidate stream saturated its cap or lacks complete calling territory")
    runtime = plan["runtime"]
    hashes = {"config": record["sha256"], "bundle": native.json_digest(bundle),
              "reference": index["reference_sha256"], "fai": index["sha256"],
              "discovery": runtime["discovery"]["sha256"], "alignment": runtime["alignment"]["sha256"]}

    def scoring_allele(identity, _):
        chrom, pos = identity["contig"], identity["position"]
        ref, alt = identity["ref"], identity["alt"]
        if len(ref) != 1 or len(alt) != 1:
            return None
        if type(pos) is not int or pos < 1 or not calling.contains(chrom, pos - 1, pos):
            raise ValueError(f"native allele lies outside the frozen calling scope: {chrom}:{pos}")
        if scoring.contains(chrom, pos - 1, pos):
            return canonical_key(chrom, pos, ref, alt)
        return None

    return native.native_outputs(paths, None, hashes, bundle["prediction_contract"],
                                 allele_key=scoring_allele, max_occurrences=cap)


def recount(keys, scratch, plan, reference, samtools):
    loci = {}
    for chrom, pos, ref, _ in keys:
        if loci.setdefault((chrom, pos), ref) != ref:
            raise ValueError(f"conflicting reference at {chrom}:{pos}")
    bed = scratch / "scoring-sites.bed"
    bed.write_text("".join(f"{c}\t{p - 1}\t{p}\n" for c, p in sorted(loci)), encoding="utf-8")
    fd_roles = {(r["role"], r["data_type"]): r for r in plan["fd_roles"]}

    def measure(role):
        bam, idx = (Path(fd_roles[role, kind]["path"]) for kind in ("bam", "bai"))
        sliced = scratch / f"{role}.bam"
        corrected, binding = review.pileup(samtools, bam, bed, reference, sliced, loci)
        if not Path(binding["index"]["path"]).samefile(idx):
            raise ValueError(f"{role} recount did not use its frozen index")
        for kind, source in (("bam", bam), ("bai", idx)):
            with source.open("rb") as stream:
                md5 = hashlib.file_digest(stream, lambda: hashlib.md5(usedforsecurity=False)).hexdigest()
            if md5 != fd_roles[role, kind]["md5"]:
                raise ValueError(f"{role} {kind} differs from the verified FD manifest")
        before = {}
        if role == "tumor":
            raw = review.command([samtools, "mpileup", "--ff", review.EXCLUDED_FLAGS,
                                  "-q", review.MAPQ, "-Q", review.BASEQ, "-d", "0",
                                  "-f", reference, "-l", bed, "-x", sliced])
            for line in raw.stdout.splitlines():
                chrom, pos, ref, depth, bases, quals = line.split("\t")
                loc = chrom, int(pos)
                if loc in before or loci.get(loc) != ref.upper() or (int(depth) and int(depth) != len(quals)):
                    raise ValueError(f"bad raw FD pileup evidence at {loc}")
                before[loc] = review.count_bases(bases, ref.upper()) if int(depth) else {}
            if raw.stderr.strip():
                binding["samtools_stderr"]["mpileup_without_overlap_adjustment"] = raw.stderr.strip()
        if any(review.file_stat(Path(binding[k]["path"])) != {
                k2: binding[k][k2] for k2 in ("size", "mtime_ns", "inode", "device")}
               for k in ("alignment", "index")):
            raise ValueError(f"original FD {role} reads changed during recount")
        return corrected, before, binding

    with ThreadPoolExecutor(max_workers=2) as pool:
        (tumor, raw, tumor_binding), (normal, _, normal_binding) = pool.map(measure, ("tumor", "normal"))
    return tumor, raw, normal, {"tumor": tumor_binding, "normal": normal_binding,
                                "sampled_bed_sha256": native.sha256(bed), "samtools_version":
                                review.command([samtools, "--version-only"]).stdout.strip(),
                                "observed_tumor_sites": len(tumor), "observed_normal_sites": len(normal)}


def write_evidence(path, keys, truth, other, observed, reads):
    tumor, raw, normal, _ = reads
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(head.COLUMNS)
        for key in sorted(keys):
            locus, alt = key[:2], key[-1]
            bd, ba, _ = review.observation(raw.get(locus), alt)
            ad, aa, _ = review.observation(tumor.get(locus), alt)
            nd, na, _ = review.observation(normal.get(locus), alt)
            # Mate-adjusted base quality can recover a usable observation in just one view.
            if bd or ad:
                ba, aa = ba or 0, aa or 0
            flags = [int(key in group) for group in (truth, other, observed["dna"][0], observed["dna_rna"][0],
                                                      observed["dna"][1], observed["dna_rna"][1])]
            writer.writerow((*key, *flags, ba, aa, nd, na))


def run(args):
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("full FD output directory must be fresh")
    payload, plan_binding = read_bound(args.plan, {"sha256": args.plan_sha256})
    plan = json.loads(payload)
    if plan["schema"] != SCHEMA or plan["reference"] != "GRCh38" or set(plan["configs"]) != set(head.MODES):
        raise ValueError("expected a frozen full native FD GRCh38 plan for both modes")
    calling, scoring = territories(plan)
    truth, other = truth_sets(plan, scoring)
    runtime = plan["runtime"]
    bundle, index = (json_bound(runtime[name]) for name in ("bundle", "reference_index"))
    prior = json_bound(plan["prior_fd_panel_plan"])
    if (any(prior[name]["sha256"] != plan[name]["sha256"] for name in ("head", "policy", "manifest"))
            or any(prior["runtime"][name]["sha256"] != runtime[name]["sha256"] for name in runtime)
            or bundle["model"]["sha256"] != plan["checkpoint"]["sha256"]
            or not Path(bundle["model"]["path"]).samefile(check_file(plan["checkpoint"]))
            or plan["recall_policy"] != {"minimum_corrected_alt2_fp_reduction_percent": MIN_REDUCTION_PERCENT,
                                         "lost_highconf_truth": 0}):
        raise ValueError("full FD plan changes the frozen panel head, checkpoint, runtime, or decision gate")
    check_file(plan["policy"])
    for name in ("discovery", "alignment", "prepare", "prediction"):
        check_file(runtime[name])
    check_file(plan["manifest"])
    reference = Path(json_bound(plan["configs"]["dna"])["reference"]["fasta"])
    if not Path(json_bound(plan["configs"]["dna_rna"])["reference"]["fasta"]).samefile(reference):
        raise ValueError("full FD configurations use different references")
    reference_stat = review.file_stat(reference)
    fai = Path(f"{reference}.fai")
    if native.sha256(fai) != index["sha256"]:
        raise ValueError("reference index differs from the frozen full FD runtime")
    observed = {mode: native_mode(args.run_root, mode, plan, calling, scoring, bundle, index)
                for mode in head.MODES}
    keys = truth | observed["dna"][0] | observed["dna_rna"][0]
    head_data, head_binding = read_bound(Path(plan["head"]["path"]), plan["head"])
    with tempfile.TemporaryDirectory(prefix=".full-fd-", dir=output.parent) as directory:
        scratch = Path(directory)
        stage = scratch / "result"
        stage.mkdir()
        reads = recount(keys, scratch, plan, reference, args.samtools)
        if review.file_stat(reference) != reference_stat or native.sha256(fai) != index["sha256"]:
            raise ValueError("frozen reference changed during FD read recount")
        evidence = stage / "evidence.tsv"
        write_evidence(evidence, keys, truth, other, observed, reads)
        score = head.replay(head.observations(evidence.read_bytes()), head.frozen_head(head_data))
        for mode in score["modes"].values():
            comparator = mode["native_normal"]["corrected_alt2"]["fp"]
            improvement = mode["corrected_alt2_fp_reduction"]
            mode["full_territory_pass"] = (mode["technical_pass"] and
                                           100 * improvement >= MIN_REDUCTION_PERCENT * comparator)
        result = {"schema": "wes_alt2_full_fd_replay.v1", "reference": "GRCh38",
                  "scope": "full SEQC2 FD native technical comparison with shared same-donor RNA",
                  "production_qualified": False, "calling_bases": calling.bases, "scoring_bases": scoring.bases,
                  "inputs": {"plan": plan_binding, "head": head_binding},
                  "runs": {m: {"manifests": o[2], "counts": o[3]} for m, o in observed.items()},
                  "read_provenance": reads[3], "python": platform.python_version(),
                  "outputs": {"evidence.tsv": {"sha256": native.sha256(evidence), "rows": len(keys)}},
                  "implementation": {m.__name__: native.sha256(Path(m.__file__)) for m in (head, native, review)},
                  "evaluator_sha256": native.sha256(Path(__file__)),
                  "minimum_relative_alt2_fp_reduction_percent": MIN_REDUCTION_PERCENT,
                  "full_territory_pass": all(m["full_territory_pass"] for m in score["modes"].values()), **score}
        (stage / "report.json").write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
                                           encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("full FD output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for option in ("plan", "run-root", "outdir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--plan-sha256", required=True)
    parser.add_argument("--samtools", default="samtools")
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError, csv.Error) as error:
        parser.exit(2, f"full FD replay failed: {error}\n")


if __name__ == "__main__":
    main()
