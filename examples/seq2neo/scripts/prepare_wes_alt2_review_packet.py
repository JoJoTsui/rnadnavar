#!/usr/bin/env python3
"""Collect exact-allele observations for an exploratory paired WES review."""

import argparse
import csv
import gzip
import json
import os
import platform
import random
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from audit_wes_alt2_evidence import (
    depth_band,
    read_json,
    required_zero_alt_depth,
    write_json,
)
from replay_wes_alt2_inventory import (
    KEY,
    TRAIN,
    VIEWS,
    allele_key,
    bind,
    sha256,
    tsv_reader,
)

ROLES = ("source_tumor", "alternate_tumor", "alternate_normal")
INVENTORY_FIELDS = (
    "depth_band", "stratum", "screen_eligibility", "candidate_membership",
    "alt_agreement", "precap_td_depth", "precap_td_alt", "precap_td_vaf",
)
OBSERVATION_FIELDS = (
    *KEY, "alternate_sample_id", *INVENTORY_FIELDS, "inclusion_probability", "required_zero_alt_depth_95",
    *(f"{role}_{field}" for role in ROLES for field in ("depth", "alt", "status")), "review_state",
)
MAPQ = "20"
BASEQ = "20"
EXCLUDED_FLAGS = "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
CONFIDENCE = 0.95
OUTPUT_TABLE = "observations.tsv"


def released_pools(receipt):
    pools = {}
    bindings = {}
    for name in ("train_pool", "reserved"):
        declaration = receipt["inputs"]["sample_pools"][name]
        path = Path(declaration["path"])
        bindings[name] = bind(path, declaration["sha256"])
        pool = json.loads(path.read_text(encoding="utf-8"))
        records = {
            row["sample_id"]: row for row in pool["samples"] if row["sample_pool"] == name
        }
        if pool["schema_version"] != 1 or len(records) != len(pool["samples"]):
            raise ValueError(f"{path}: inconsistent or duplicate sample pool declarations")
        pools[name] = records
    return pools, bindings


def pair_inputs(path, receipt, pools, train_manifest):
    pairs = read_json(path, "wes_alt2_review_pairs.v1")["pairs"]
    if not isinstance(pairs, list) or not pairs:
        raise ValueError("provide at least one source and alternate pair")
    by_sample = {}
    for pair in pairs:
        source = pair["sample_id"]
        alternate = pair["alternate_sample_id"]
        if (source not in receipt["inputs"]["samples"] or source in by_sample
                or not isinstance(alternate, str) or not re.fullmatch(r"PRJNA[0-9]+_[0-9]+", alternate)
                or alternate == source):
            raise ValueError("provide one distinct alternate per released source sample")
        for sample in (source, alternate):
            if sample in pools["reserved"]:
                raise ValueError(f"{sample}: reserved sample cannot appear in a training review pair")
            if sample not in pools["train_pool"]:
                raise ValueError(f"{sample}: outside the released training pool")
        paths = {role: (path.parent / pair[role]).resolve() for role in ROLES}
        for role, sample, field in (
            ("source_tumor", source, "tumor_dna"),
            ("alternate_tumor", alternate, "tumor_dna"),
            ("alternate_normal", alternate, "normal_dna"),
        ):
            released = train_manifest.parent / pools["train_pool"][sample][field]
            if not paths[role].samefile(released):
                raise ValueError(f"{sample}: {role} does not match the released training manifest")
        by_sample[source] = {
            "alternate_sample_id": alternate,
            **paths,
        }
        alignments = [by_sample[source][role].stat() for role in ROLES]
        if len({(stat.st_dev, stat.st_ino) for stat in alignments}) != len(ROLES):
            raise ValueError(f"{source}: source tumor, alternate tumor and alternate normal must be distinct files")
    return by_sample


def select_rows(inventory, declaration, samples, limit, seed):
    bind(inventory, declaration["sha256"])
    groups = defaultdict(list)
    seen = set()
    count = 0
    with gzip.open(inventory, "rt", encoding="utf-8", newline="") as stream:
        for row in tsv_reader(stream, (*KEY, *INVENTORY_FIELDS, "admission"), inventory):
            count += 1
            sample = row["sample_id"]
            if sample not in samples or row["alt_agreement"] != "both_alt2":
                continue
            key = allele_key(row, KEY, sample, inventory)
            depth = int(row["precap_td_depth"])
            af = float(row["precap_td_vaf"])
            if (key in seen or key[1] not in TRAIN or depth < 2 or row["depth_band"] != depth_band(depth)
                    or not 0 < af <= 1 or row["precap_td_alt"] != "2" or row["admission"] != "unassessed"
                    or row["screen_eligibility"] != "primary" or row["candidate_membership"] != "exact_match"):
                raise ValueError(f"{inventory}: invalid or duplicate exploratory ALT2 row {key}")
            seen.add(key)
            groups[sample, row["depth_band"]].append((key, {field: row[field] for field in INVENTORY_FIELDS}))
    if count != declaration["rows"]:
        raise ValueError(f"{inventory}: inventory receipt count mismatch")

    selection = {}
    population = {}
    for sample in samples:
        rng = random.Random(seed)
        chosen = {}
        population[sample] = {}
        for (group_sample, band), rows in sorted(groups.items()):
            if group_sample != sample:
                continue
            size = min(limit, len(rows))
            population[sample][band] = {"available": len(rows), "selected": size}
            for key, row in rng.sample(rows, size):
                chosen[key] = {**row, "inclusion_probability": size / len(rows)}
        if not chosen:
            raise ValueError(f"{sample}: no exact candidate/precap ALT2 rows in the primary view")
        selection[sample] = chosen
    return selection, population


def count_bases(bases, reference):
    """Count A/C/G/T symbols after consuming pileup control and indel tokens."""
    counts = Counter()
    i = 0
    while i < len(bases):
        symbol = bases[i]
        i += 1
        if symbol == "^":
            if i >= len(bases):
                raise ValueError("truncated mpileup read start")
            i += 1
        elif symbol in "+-":
            digits = re.match(r"[0-9]+", bases[i:])
            if not digits:
                raise ValueError("missing mpileup indel length")
            i += len(digits[0]) + int(digits[0])
            if i > len(bases):
                raise ValueError("truncated mpileup indel")
        elif symbol in ".,":
            counts[reference] += 1
        elif symbol.upper() in "ACGT":
            counts[symbol.upper()] += 1
        elif symbol not in "Nn$*#<>":
            raise ValueError(f"unexpected mpileup token {symbol!r}")
    return counts


def command(args):
    result = subprocess.run(args, capture_output=True, encoding="utf-8", errors="replace", check=False)
    if result.returncode:
        raise ValueError(f"samtools {args[1]} failed ({result.returncode}): {result.stderr.strip()}")
    return result


def file_stat(path):
    stat = path.stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns, "device": stat.st_dev, "inode": stat.st_ino}


def pileup(samtools, alignment, bed, reference, slice_path, loci):
    if alignment.suffix != ".bam":
        raise ValueError(f"{alignment}: expected an indexed BAM")
    indexes = (alignment.with_suffix(".bam.bai"), alignment.with_suffix(".bai"),
               alignment.with_suffix(".bam.csi"), alignment.with_suffix(".csi"))
    index = next((path for path in indexes if path.is_file()), None)
    if index is None:
        raise ValueError(f"{alignment}: no BAI or CSI index")
    index_sha = sha256(index)
    index_stat = file_stat(index)
    alignment_stat = file_stat(alignment)
    view = command([samtools, "view", "--no-PG", "-u", "-M", "-L", bed, "-o", slice_path, "-X", alignment, index])
    result = command([samtools, "mpileup", "--ff", EXCLUDED_FLAGS, "-q", MAPQ, "-Q", BASEQ, "-d", "0",
                      "-f", reference, "-l", bed, slice_path])
    found = {}
    for line in result.stdout.splitlines():
        chrom, pos, ref, depth, bases, qualities = line.split("\t")
        key = chrom, int(pos)
        if key not in loci or key in found or ref.upper() != loci[key]:
            raise ValueError(f"{alignment}: unexpected locus or reference in pileup at {chrom}:{pos}")
        counts = count_bases(bases, ref.upper()) if int(depth) else Counter()
        if len(qualities) != int(depth) and int(depth) != 0:
            raise ValueError(f"{alignment}: inconsistent base quality count at {chrom}:{pos}")
        found[key] = counts
    if file_stat(alignment) != alignment_stat or file_stat(index) != index_stat or sha256(index) != index_sha:
        raise ValueError(f"{alignment}: alignment or index changed during review")
    return found, {"alignment": {"path": str(alignment), **alignment_stat},
                   "index": {"path": str(index), "sha256": index_sha, **index_stat},
                   "sampled_bam_sha256": sha256(slice_path),
                   "samtools_stderr": {
                       name: output.stderr.strip() for name, output in (("view", view), ("mpileup", result))
                       if output.stderr.strip()
                   }}


def observation(counts, alt, zero_depth=None):
    if counts is None:
        return "", "", "no_pileup"
    depth = sum(counts.values())
    if depth == 0:
        return "", "", "no_usable_base"
    support = counts[alt]
    if support:
        return depth, support, "alt_observed"
    if zero_depth is None:
        return depth, support, "zero_alt"
    return depth, support, "zero_alt_below_depth" if depth < zero_depth else "zero_alt_at_or_above_depth"


def collect_sample(args, stage, writer, chosen, pair):
    loci = {}
    for _, chrom, pos, ref, _ in chosen:
        if loci.setdefault((chrom, pos), ref) != ref:
            raise ValueError(f"conflicting REF alleles at {chrom}:{pos}")
    bed = stage / "loci.bed"
    with bed.open("w", encoding="utf-8") as stream:
        for chrom, pos in sorted(loci):
            stream.write(f"{chrom}\t{pos-1}\t{pos}\n")
    bindings = {"alternate_sample_id": pair["alternate_sample_id"], "intervals_sha256": sha256(bed)}
    by_role = {}
    slice_path = stage / "slice.bam"
    for role in ROLES:
        by_role[role], bindings[role] = pileup(args.samtools, pair[role], bed, args.reference, slice_path, loci)
        slice_path.unlink()
    bed.unlink()
    status_counts = {role: Counter() for role in ROLES}
    for key, row in sorted(chosen.items()):
        _, chrom, pos, _, alt = key
        af = float(row["precap_td_vaf"])
        required = 1 if af == 1 else required_zero_alt_depth(af, CONFIDENCE)
        row.update(dict(zip(KEY, key)))
        row.update(alternate_sample_id=pair["alternate_sample_id"], required_zero_alt_depth_95=required,
                   review_state="specimen_linkage_and_independent_review_required")
        for role in ROLES:
            values = observation(by_role[role].get((chrom, pos)), alt, required if role == "alternate_tumor" else None)
            row.update({f"{role}_{field}": value for field, value in zip(("depth", "alt", "status"), values)})
            status_counts[role][values[-1]] += 1
        writer.writerow(row)
    return bindings, status_counts


def run(args):
    if args.outdir.exists() or args.outdir.is_relative_to(args.inventory_dir) or args.per_depth < 1:
        raise ValueError("provide a fresh output directory outside the inventory and a positive --per-depth")
    receipt_path = args.inventory_dir / "receipt.json"
    inventory_receipt_sha = sha256(receipt_path)
    receipt = read_json(receipt_path, "wes_alt2_inventory_receipt.v1")
    if receipt["reference"]["build"] != "GRCh38" or receipt["train_contigs"] != list(TRAIN):
        raise ValueError("inventory reference or split differs from the pilot contract")
    pairs_sha = sha256(args.pairs)
    pools, pool_bindings = released_pools(receipt)
    pairs = pair_inputs(args.pairs, receipt, pools, Path(pool_bindings["train_pool"]["path"]))
    name = VIEWS["primary"]
    selection, population = select_rows(args.inventory_dir / name, receipt["outputs"][name], pairs,
                                        args.per_depth, args.seed)
    reference = bind(args.reference, receipt["reference"]["fasta_sha256"])
    fai = args.reference.with_name(args.reference.name + ".fai")
    fai_sha = sha256(fai)
    reference_stat = file_stat(args.reference)
    version = command([args.samtools, "--version"])
    environment = {"python": platform.python_version(), "samtools": version.stdout.splitlines()[:2]}
    if version.stderr.strip():
        environment["samtools_version_stderr"] = version.stderr.strip()
    bindings = {}
    counts = {}
    with tempfile.TemporaryDirectory(dir=args.outdir.parent, prefix=f".{args.outdir.name}.") as staging:
        stage = Path(staging) / "packet"
        stage.mkdir()
        table = stage / OUTPUT_TABLE
        with table.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=OBSERVATION_FIELDS, delimiter="\t")
            writer.writeheader()
            for sample, chosen in sorted(selection.items()):
                bindings[sample], counts[sample] = collect_sample(args, stage, writer, chosen, pairs[sample])
        if file_stat(args.reference) != reference_stat or sha256(fai) != fai_sha:
            raise ValueError("reference or FASTA index changed during review")
        if sha256(receipt_path) != inventory_receipt_sha or sha256(args.pairs) != pairs_sha:
            raise ValueError("inventory receipt or pair manifest changed during review")
        for declared in pool_bindings.values():
            bind(Path(declared["path"]), declared["sha256"])
        rows = sum(len(chosen) for chosen in selection.values())
        write_json(stage / "receipt.json", {
            "schema": "wes_alt2_exploratory_review_packet.v1",
            "adjudication": "not_performed", "training_approved": False,
            "reference": {**receipt["reference"], **reference, "fai_sha256": fai_sha},
            "inputs": {"inventory_receipt": {"path": str(receipt_path), "sha256": inventory_receipt_sha},
                       "primary_inventory": receipt["outputs"][name],
                       "sample_pools": pool_bindings,
                       "pair_manifest": {"path": str(args.pairs), "sha256": pairs_sha}, "pairs": bindings},
            "environment": environment,
            "implementation_sha256": sha256(Path(__file__)),
            "policy": {"selection": "primary exact candidate/precap ALT2, random within sample and depth band",
                       "seed": args.seed, "per_depth": args.per_depth, "min_mapq": int(MAPQ),
                       "min_baseq": int(BASEQ), "excluded_flags": EXCLUDED_FLAGS, "baq": True,
                       "mate_overlap_corrected": True, "include_anomalous_pairs": False, "depth_cap": None,
                       "depth": "ACGT base observations", "alt_zero_depth_confidence": CONFIDENCE,
                       "pos_basis": "VCF 1-based"},
            "population": population, "status_counts": counts,
            "outputs": {OUTPUT_TABLE: {"rows": rows, "sha256": sha256(table)}},
        })
        os.rename(stage, args.outdir)
    print(json.dumps({"state": "exploratory", "rows": rows, "outdir": str(args.outdir)}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("inventory-dir", "pairs", "reference", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--per-depth", type=int, default=24)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.outdir.is_symlink():
        parser.error("output directory must be fresh")
    args.inventory_dir = args.inventory_dir.resolve()
    args.outdir = args.outdir.resolve()
    args.pairs = args.pairs.absolute()
    args.reference = args.reference.absolute()
    try:
        run(args)
    except (OSError, ValueError, TypeError, KeyError, AttributeError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
