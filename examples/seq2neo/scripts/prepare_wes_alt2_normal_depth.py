#!/usr/bin/env python3
"""Replay frozen native feature encoding with indexed matched-normal substitutions."""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import os
import platform
import sys
import tempfile
from contextlib import ExitStack
from dataclasses import asdict
from pathlib import Path

import numpy as np
from prepare_wes_alt2_review_packet import file_stat
from replay_wes_alt2_inventory import sha256
from review_wes_alt2_residual_mechanisms import (
    frozen_matching,
    native_seal,
    read_plan,
    stage_receipts,
)

CAPS = (8, 20)
SEEDS = (17, 41, 73)
NORMAL_INDEX = 1
MODAL_FIELDS = {
    "precap", "presence", "pileup_counts", "pileup_aux", "candidate_counts",
    "candidate_quality_known", "pileup_presence",
}
NORMAL = "normal_dna"
WGS_ARMS = ("wgs_full", *(f"wgs_cap{cap}_s{seed}" for seed in SEEDS for cap in CAPS))
ARMS = ("native_clone", *WGS_ARMS)


def ranked_templates(reads, seed, occurrence):
    names = {read.query_name for read in reads}
    if any(not isinstance(name, str) or name in ("", "*") for name in names):
        raise ValueError("indexed alignment has a missing query name")
    salt = f"{seed}\0{occurrence}\0".encode()
    return sorted(names, key=lambda name: (hashlib.sha256(salt + name.encode("utf-8")).digest(), name))


def sparse_templates(reads, seed, occurrence, caps=CAPS):
    ranks = ranked_templates(reads, seed, occurrence)
    result = {}
    for cap in caps:
        wanted = set(ranks[:cap])
        result[cap] = [read for read in reads if read.query_name in wanted]
    return result


def verify_arrays(original, replacement, *, normal_only):
    if original.keys() != replacement.keys():
        raise ValueError("encoded feature array layout differs")
    for name, left in original.items():
        right = replacement[name]
        if normal_only and name.startswith(NORMAL + "."):
            if left.dtype != right.dtype or left.shape[1:] != right.shape[1:]:
                raise ValueError(f"encoded normal read array schema differs: {name}")
            continue
        if left.shape != right.shape or left.dtype != right.dtype:
            raise ValueError(f"encoded array dimensions or dtype differ: {name}")
        if normal_only and name in MODAL_FIELDS:
            if not left.ndim or left.shape[0] != 3:
                raise ValueError(f"encoded array expected exactly three modality rows: {name}")
            left, right = left[[0, 2]], right[[0, 2]]
        if left.tobytes() != right.tobytes():
            raise ValueError(f"encoded array values differ: {name}")


def native_identity(row):
    allele = row["identity"]
    return tuple(allele[key] for key in ("contig", "position", "ref", "alt"))


class WindowReads:
    """Present a single original native alignment response to the feature encoder."""

    def __init__(self, occurrence_id, identity, reads):
        self.occurrence = occurrence_id
        self.identity = {key: identity[key] for key in ("contig", "position", "ref", "alt")}
        self.reads = reads

    def fetch(self, occurrence, identity):
        if (occurrence, identity) != (self.occurrence, self.identity):
            raise ValueError("production feature encoder changed the frozen exact candidate")
        return self.reads


def bind_sources(config, giab, prior):
    selected = {("WES_IL_1", "tumor"), ("WES_IL_1", "normal"), ("WGS_IL_1", "normal")}
    expected = {(library, role, kind) for library, role in selected for kind in ("bam", "bai")}
    rows = {}
    with giab.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t", strict=True):
            key = (row["pair_id"], row["role"], row["data_type"])
            if key in expected:
                if key in rows or row["verification"] != "md5":
                    raise ValueError("GIAB manifest contains duplicate or unverified alignment roles")
                rows[key] = row
    if set(rows) != expected:
        raise ValueError("GIAB manifest does not bind the native WES pair and WGS normal")

    binding = {}
    for library, role in sorted(selected):
        bam, bai = (rows[library, role, kind] for kind in ("bam", "bai"))
        alignment, index = (Path(source["path"]) for source in (bam, bai))
        if not alignment.is_absolute() or not index.is_absolute():
            raise ValueError("GIAB alignment and index paths must be absolute")
        a_stat, i_stat = file_stat(alignment), file_stat(index)
        idx = index.read_bytes()
        index_sha = hashlib.sha256(idx).hexdigest()
        if (a_stat["size"] != int(bam["bytes"]) or i_stat["size"] != int(bai["bytes"])
                or hashlib.md5(idx, usedforsecurity=False).hexdigest() != bai["md5"]):
            raise ValueError(f"GIAB alignment sizes or index MD5 differ for {library}/{role}")
        label = f"{role}_dna"
        if library == "WES_IL_1":
            sample, = (entry for entry in config["samples"] if entry["role"] == label)
            current = prior["bindings"][label]
            if (not alignment.samefile(sample["bam"]) or not index.samefile(sample["bai"])
                    or not alignment.samefile(current["alignment"]["path"])
                    or not index.samefile(current["index"]["path"]) or index_sha != current["index"]["sha256"]
                    or any(a_stat[key] != current["alignment"][key] for key in ("size", "inode", "mtime_ns"))):
                raise ValueError(f"native WES {role} differs from the sealed recount alignment")
        binding[library, role] = {
            "alignment": {"path": str(alignment), "published_md5": bam["md5"], **a_stat},
            "index": {"path": str(index), "md5": bai["md5"], "sha256": index_sha, **i_stat},
        }
    if len({(row["alignment"]["device"], row["alignment"]["inode"]) for row in binding.values()}) != len(selected):
        raise ValueError("native WES and alternate WGS alignments must be distinct")
    return binding


def check_sources(bindings):
    for (library, role), bound in bindings.items():
        for kind in ("alignment", "index"):
            entry = bound[kind]
            path = Path(entry["path"])
            if any(entry[key] != value for key, value in file_stat(path).items()):
                raise ValueError(f"{library}/{role} {kind} changed during normal-depth preparation")
            if kind == "index" and sha256(path) != entry["sha256"]:
                raise ValueError(f"{library}/{role} index changed during normal-depth preparation")


def sampled_alignment(digests, sample, reads, occurrence, canonical_bytes):
    digest, count = digests.setdefault(sample, (hashlib.sha256(), 0))
    digest.update(canonical_bytes({"occurrence_id": occurrence, "records": len(reads)}) + b"\n")
    for read in reads:
        digest.update(canonical_bytes(asdict(read)) + b"\n")
    digests[sample] = (digest, count + len(reads))


def live_inputs(args):
    # Import only the explicitly selected, hash-checked native calling implementation.
    sys.path.insert(0, str(args.candidate_tools.resolve()))
    from evosomatic_calling.artifacts import load_candidates, verify_manifest
    from evosomatic_calling.bundle import load_bundle
    from evosomatic_calling.native import implementation_identity
    from evosomatic_calling.stages import iter_prepared_records

    plan, inputs = read_plan(args.plan, args.plan_sha256)
    native, sealed, seal = native_seal(inputs)
    if native.resolve() != args.native_dir.resolve():
        raise ValueError("specified native artifact directory differs from the sealed plan")
    fai, giab = Path(plan["reference_fai"]), Path(plan["giab_manifest"])
    frozen, replay, recount = stage_receipts(native, sealed, inputs[fai])
    panel, _ = frozen_matching(native, frozen, replay, plan["rows"])
    frozen_inputs = {Path(path).name: (Path(path), digest) for path, digest in frozen["inputs"].items()}
    bundle_path, bundle_sha = frozen_inputs["bundle.json"]
    if sha256(bundle_path) != bundle_sha:
        raise ValueError("published inference bundle checksum mismatch")
    bundle = load_bundle(bundle_path)
    candidates, occurrences = load_candidates(native / "candidates")
    directory = native / "features"
    features = verify_manifest(directory, "evosomatic.prepared.v1")
    if (implementation_identity() != features["calling_implementation"]
            or features["candidate_identity_sha256"] != candidates["identity_sha256"]
            or features["bundle_identity_sha256"] != bundle["identity_sha256"]
            or features["feature_contract_sha256"] != bundle["feature_identity_sha256"]
            or features["reference_index"]["sha256"] != inputs[fai]):
        raise ValueError("frozen stage source, candidate, feature or reference identity mismatch")
    if any(bundle["document"]["model_config"][setting] for setting in ("use_read_evo2", "use_genome")):
        raise ValueError("normal-depth replay has no embedding substitution contract")
    index = candidates["reference"]["index_binding"]
    if (not Path(index["path"]).samefile(fai)
            or index["reference_sha256"] != candidates["reference"]["sha256"]
            or features["reference_index"]["source"] != index):
        raise ValueError("native stage reference index source does not match the frozen panel")
    aligner = features["alignment_producer"]
    binary, expected = frozen_inputs[Path(aligner["path"]).name]
    if aligner["sha256"] != expected or sha256(binary) != expected:
        raise ValueError("frozen native alignment worker identity mismatch")
    config = copy.deepcopy(candidates["config"])
    bindings = bind_sources(config, giab, recount)
    requested = {}
    for row in occurrences:
        key = native_identity(row)
        if key in panel:
            if key in requested:
                raise ValueError("more than one native occurrence for a frozen exact SNV")
            requested[key] = row
    if set(requested) != set(panel):
        raise ValueError("native candidates do not cover every site in the fixed panel")
    selected = {}
    for row in iter_prepared_records(directory, features, occurrences):
        key = native_identity(row)
        if key in requested:
            occurrence = requested[key]
            if row["status"] != "SCORED" or any(row[field] != occurrence[field]
                                              for field in ("ordinal", "occurrence_id", "identity")):
                raise ValueError("native prepared occurrence differs from the frozen exact SNV")
            selected[key] = row
    if set(selected) != set(panel):
        raise ValueError("native features do not cover every site in the fixed panel")
    return {
        "native": native, "seal": seal, "seal_sha256": inputs[seal], "features": features,
        "panel": panel, "occurrences": requested, "prepared": selected, "bundle": bundle,
        "candidates": candidates, "config": config, "alignment_producer": aligner, "bindings": bindings,
    }


def encode_features(bound, work):
    from evosomatic_calling.artifacts import canonical_bytes
    from evosomatic_calling.native import NativeFeaturePreparer
    from evosomatic_calling.reference import reference_reader
    from evosomatic_calling.rust_alignment import RustPreparationHandle
    from evosomatic_calling.stages import sample_arrays, sample_from_arrays

    frozen, bundle, config = bound["candidates"], bound["bundle"], bound["config"]
    aligner = bound["alignment_producer"]
    features = NativeFeaturePreparer(bundle)
    wgs = bound["bindings"]["WGS_IL_1", "normal"]
    wgs_config = copy.deepcopy(config)
    alternate, = (sample for sample in wgs_config["samples"] if sample["role"] == NORMAL)
    alternate.update(sample_id="WGS_IL_N_1", bam=wgs["alignment"]["path"], bai=wgs["index"]["path"])
    array_packs, records, digests = {arm: {} for arm in ARMS}, [], {}
    with ExitStack() as stack:
        reference = frozen["reference"]
        fasta = stack.enter_context(reference_reader(reference["path"], work, reference["index_binding"]))
        config["reference"]["fasta"] = wgs_config["reference"]["fasta"] = str(fasta.path)
        readers = []
        for collection, run_config in (("wes-reads", config), ("wgs-reads", wgs_config)):
            path = work / collection
            path.mkdir()
            readers.append(stack.enter_context(RustPreparationHandle(
                aligner["path"], aligner["sha256"], run_config, path,
            )))
        wes_reads, wgs_reads = readers
        for i, (key, info) in enumerate(sorted(bound["panel"].items())):
            prefix = f"s{i:04d}"
            occurrence, prepared = bound["occurrences"][key], bound["prepared"][key]
            oid, identity = occurrence["occurrence_id"], occurrence["identity"]
            original_reads = wes_reads.fetch(oid, identity)
            alternate_reads = wgs_reads.fetch(oid, identity)[NORMAL]
            for role, sample in original_reads.items():
                sampled_alignment(digests, ("WES_IL_1", role.removesuffix("_dna")), sample, oid, canonical_bytes)
            sampled_alignment(digests, ("WGS_IL_1", "normal"), alternate_reads, oid, canonical_bytes)
            replacements = {"native_clone": original_reads[NORMAL], "wgs_full": alternate_reads}
            for seed in SEEDS:
                for cap, reads in sparse_templates(alternate_reads, seed, oid).items():
                    replacements[f"wgs_cap{cap}_s{seed}"] = reads
            with np.load(bound["native"] / "features" / prepared["feature_file"], allow_pickle=False) as frozen_arrays:
                archive = sample_from_arrays(prepared, frozen_arrays)
            archive_fields = {name.removeprefix("s."): value for name, value in sample_arrays(archive, "s").items()}
            for arm, normal in replacements.items():
                _, sample = features.prepare(occurrence, frozen, fasta, WindowReads(
                    oid, identity, {**original_reads, NORMAL: normal},
                ))
                if any(sample[field] != archive[field] for field in ("variant_type", "length_delta")):
                    raise ValueError(f"{oid}/{arm}: immutable site/type values differ")
                arrays = sample_arrays(sample, prefix)
                encoded = {name.removeprefix(prefix + "."): value for name, value in arrays.items()}
                try:
                    verify_arrays(archive_fields, encoded, normal_only=arm != "native_clone")
                except ValueError as error:
                    raise ValueError(f"{oid}/{arm}: {error}") from error
                array_packs[arm].update(arrays)
                records.append({
                    "occurrence_id": oid, "identity": identity, "arm": arm, "feature_file": f"{arm}.npz",
                    "feature_array_prefix": prefix,
                    "sample_metadata": {field: sample[field] for field in ("audit", "variant_type", "length_delta")},
                    "panel_group": info["group"], "pair": info["pair"], "stratum": info["stratum"],
                    "raw_normal_reads": len(normal), "raw_normal_templates": len({read.query_name for read in normal}),
                    "normal_visibility": bool(sample["presence"][NORMAL_INDEX]),
                    "normal_pileup_visibility": bool(sample["pileup_presence"][NORMAL_INDEX]),
                    "normal_precap": sample["precap"][NORMAL_INDEX].tolist(),
                    "normal_feature_rows": len(sample["modalities"][NORMAL]["read_base"]),
                })
    for source, binding in bound["bindings"].items():
        digest, nrecords = digests[source]
        binding.update(sampled_reads_sha256=digest.hexdigest(), sampled_read_records=nrecords)
    return array_packs, records


def run(args):
    if os.path.lexists(args.outdir):
        raise ValueError("output directory must be fresh")
    bound = live_inputs(args)
    from evosomatic_calling.bundle import recheck_bundle

    reference = Path(bound["candidates"]["reference"]["path"])
    reference_stat = file_stat(reference)
    with tempfile.TemporaryDirectory(prefix=".wes-normal-depth-", dir=args.outdir.parent) as directory:
        work = Path(directory)
        packet = work / "output"
        packet.mkdir(mode=0o700)
        arrays, records = encode_features(bound, work)
        if len(records) != len(bound["panel"]) * len(ARMS):
            raise ValueError("prepared feature arm coverage mismatch")
        for arm, values in arrays.items():
            np.savez(packet / f"{arm}.npz", **values)
        files = {file.name: sha256(file) for file in packet.iterdir()}
        for record in records:
            record["feature_sha256"] = files[record["feature_file"]]
        check_sources(bound["bindings"])
        recheck_bundle(bound["bundle"])
        if file_stat(reference) != reference_stat or sha256(args.plan) != args.plan_sha256:
            raise ValueError("reference or frozen plan changed during feature preparation")
        manifest = {
            "schema": "wes_alt2_normal_depth_features.v1", "status": "COMPLETE", "reference": "GRCh38",
            "sites": len(bound["panel"]), "arms": list(ARMS), "count": len(records),
            "records": records, "files": files,
            "policy": {"wgs_library": "WGS_IL_1", "template_identity": "query name (Rust wire has no read-group field)",
                       "template_caps": list(CAPS), "seeds": list(SEEDS),
                       "template_scope": "indexed 51bp windows before encoder QC",
                       "native_parity": "all model arrays byte-identical", "substitution_scope": "normal modality only"},
            "inputs": {"plan": {"path": str(args.plan), "sha256": args.plan_sha256},
                       "native_seal": {"path": str(bound["seal"]), "sha256": bound["seal_sha256"]},
                       "bundle": {"path": bound["bundle"]["path"], "sha256": bound["bundle"]["source_sha256"],
                                  "checkpoint": bound["bundle"]["document"]["model"],
                                  "source_closure": bound["bundle"]["document"]["consumer"]},
                       "native_feature_identity_sha256": bound["features"]["identity_sha256"],
                       "alignment_producer": bound["alignment_producer"],
                       "alignments": [{"library": library, "role": role, **row}
                                      for (library, role), row in sorted(bound["bindings"].items())]},
            "environment": {"python": platform.python_version(), "numpy": np.__version__},
            "implementation_sha256": sha256(Path(__file__)),
        }
        (packet / "manifest.json").write_text(json.dumps(manifest, sort_keys=True, indent=2, allow_nan=False) + "\n")
        if os.path.lexists(args.outdir):
            raise ValueError("output directory must be fresh")
        os.rename(packet, args.outdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("plan", "native-dir", "candidate-tools", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--plan-sha256", required=True)
    args = parser.parse_args()
    try:
        run(args)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, csv.Error) as error:
        parser.exit(2, f"native normal-depth preparation failed: {error}\n")


if __name__ == "__main__":
    main()
