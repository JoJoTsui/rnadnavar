#!/usr/bin/env python3
"""Audit template support in a frozen v3.5 primary production-candidate sample."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import platform
import tempfile
from collections import Counter
from pathlib import Path

import pysam

from prepare_wes_alt2_review_packet import released_pools
from project_wes_alt2_split_balance import people, unique_json
from replay_wes_alt2_inventory import (
    KEY,
    MAX_PRIMARY_DEPTH,
    MAX_PRIMARY_VAF,
    MIN_PRIMARY_DEPTH,
    MIN_PRIMARY_VAF_EXCLUSIVE,
    TRAIN,
    allele_key,
    sha256,
    tsv_reader,
)
from replay_wes_alt2_normal_coverage import read_bound
from review_wes_alt2_templates import (
    END_BASES,
    EXCLUDED_FLAGS,
    METRICS,
    MIN_BASEQ,
    MIN_MAPQ,
    bind_index,
    collect,
)

CAP = 16
SALT = "v35-template-probe"
TABLE = "templates.tsv"
INVENTORY_FIELDS = (
    *KEY, "depth_band", "stratum", "screen_eligibility", "candidate_membership",
    "candidate_td_alt", "alt_agreement", "precap_td_depth", "precap_td_alt", "precap_td_vaf",
)
TABLE_FIELDS = (*KEY, "role", "precap_td_depth", "precap_td_alt", "precap_td_vaf",
                "candidate_td_alt", "support", "status", *METRICS)


def bound_document(declaration):
    raw, binding = read_bound(Path(declaration["path"]).resolve(), declaration)
    return json.loads(raw, object_pairs_hook=unique_json), binding


def resolve_sources(pairs, split):
    pools, bindings = released_pools({"inputs": {"sample_pools": {
        "train_pool": split["train_pool"], "reserved": split["reserved_pool"],
    }}})
    patient_declaration = split["patient_manifest"]
    raw, patient_binding = read_bound(Path(patient_declaration["path"]).resolve(), patient_declaration)
    patients = people(raw)
    train, reserved = pools["train_pool"], pools["reserved"]
    if not train.keys().isdisjoint(reserved) or not (train.keys() | reserved.keys()) <= patients.keys():
        raise ValueError("released pool has ambiguous aliases or incomplete patient identities")
    held = {patients[alias][1] for alias in reserved}
    root = Path(bindings["train_pool"]["path"]).parent

    sources, donors, alignments = {}, set(), set()
    for pair in pairs:
        source, alternate = pair["source"], pair["alternate"]
        if source == alternate or source not in train or alternate not in train:
            raise ValueError("each pair must name distinct released training aliases")
        project, donor = patients[source]
        if donor in held:
            raise ValueError("source donor is present in the reserved pool")
        if patients[alternate][1] != donor or donor in donors:
            raise ValueError("each pair must represent a distinct donor shared by both aliases")
        bam = (root / train[source]["tumor_dna"]).resolve(strict=True)
        if bam.suffix != ".bam":
            raise ValueError(f"{bam}: expected an indexed tumor DNA BAM")
        binding = bind_index(bam, None)
        identity = (binding["alignment"]["device"], binding["alignment"]["inode"])
        if identity in alignments:
            raise ValueError("source aliases share the same tumor alignment")
        alignments.add(identity)
        donors.add(donor)
        sources[source] = {
            "alternate_sample_id": alternate, "project_id": project, "patient_id": donor,
            "source_tumor": binding,
        }
    if not sources:
        raise ValueError("provide at least one released source pair")
    return sources, {"pools": bindings, "patient_manifest": patient_binding}


def sample_inventory(declaration, receipt, sources):
    path = Path(declaration["path"]).resolve()
    raw, binding = read_bound(path, declaration)
    declared = receipt["outputs"][path.name]
    if declared["sha256"] != binding["sha256"]:
        raise ValueError("inventory receipt does not authenticate the inventory")

    eligible = {source: {} for source in sources}
    total_rows = 0
    with gzip.open(io.BytesIO(raw), "rt", encoding="utf-8", newline="") as stream:
        for row in tsv_reader(stream, INVENTORY_FIELDS, path):
            total_rows += 1
            source = row["sample_id"]
            if (source not in eligible or row["screen_eligibility"] != "primary"
                    or row["stratum"] != "EVO_ALT2_5_12"
                    or row["candidate_membership"] != "exact_match" or row["alt_agreement"] != "both_alt2"):
                continue
            key = allele_key(row, KEY, source, path)
            depth, vaf = int(row["precap_td_depth"]), float(row["precap_td_vaf"])
            if (key[1] not in TRAIN or row["depth_band"] != "20_39"
                    or not MIN_PRIMARY_DEPTH <= depth <= MAX_PRIMARY_DEPTH
                    or not MIN_PRIMARY_VAF_EXCLUSIVE < vaf <= MAX_PRIMARY_VAF
                    or row["candidate_td_alt"] != "2" or row["precap_td_alt"] != "2"):
                raise ValueError(f"inconsistent primary dual ALT2 evidence at {key}")
            if key in eligible[source]:
                raise ValueError(f"duplicate eligible exact key: {key}")
            eligible[source][key] = row
    if total_rows != declared["rows"]:
        raise ValueError("inventory row count disagrees with receipt")

    selected = {}
    for source, rows in eligible.items():
        keys = sorted(rows, key=lambda key: hashlib.sha256(
            "|".join((SALT, *map(str, key))).encode("utf-8")
        ).digest())[:CAP]
        selected[source] = [rows[key] for key in keys]
    return selected, {source: len(rows) for source, rows in eligible.items()}, binding


def write_sample(writer, rows, source):
    binding = source["source_tumor"]
    alignment = Path(binding["alignment"]["path"])
    index = Path(binding["index"]["path"])
    counts = Counter()
    with pysam.AlignmentFile(str(alignment), "rb", index_filename=str(index), require_index=True) as bam:
        for row in rows:
            observation = collect(bam, row["CHROM"], int(row["POS"]) - 1, row["ALT"])
            support = "read_policy_discordance"
            if observation["alt_records"] == 2:
                if observation["alt_templates"] == 2:
                    support = "two_distinct_templates"
                elif observation["both_alt_mates_templates"] == 1:
                    support = "redundant_mates"
            counts[support] += 1
            writer.writerow({field: row[field] for field in TABLE_FIELDS if field in row}
                            | {"role": "source_tumor", "support": support} | observation)
    if bind_index(alignment, binding) != binding:
        raise ValueError(f"alignment or index changed during audit: {alignment}")
    return dict(counts)


def run(args):
    if os.path.lexists(args.outdir):
        raise ValueError("output directory must be fresh")
    inputs, inputs_binding = bound_document({"path": args.inputs, "sha256": args.inputs_sha256})
    split, split_binding = bound_document(inputs["split_plan"])
    inventory_receipt, receipt_binding = bound_document(inputs["inventory_receipt"])
    if (inventory_receipt["schema"] != "wes_alt2_inventory_receipt.v1"
            or inventory_receipt["reference"]["build"] != "GRCh38"):
        raise ValueError("expected a GRCh38 v3.5 inventory receipt")
    sources, split_inputs = resolve_sources(inputs["pairs"], split["split_readiness"])
    rows, eligible, inventory_binding = sample_inventory(inputs["inventory"], inventory_receipt, sources)

    with tempfile.TemporaryDirectory(prefix=".wes-alt2-template-", dir=args.outdir.parent) as temp:
        stage = Path(temp) / "output"
        stage.mkdir(mode=0o700)
        table = stage / TABLE
        samples = {}
        with table.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, TABLE_FIELDS, delimiter="\t")
            writer.writeheader()
            for alias, source in sorted(sources.items()):
                support = write_sample(writer, rows[alias], source)
                samples[alias] = {**source, "eligible_rows": eligible[alias],
                                  "selected_rows": sum(support.values()), "support": support}
        written = sum(sample["selected_rows"] for sample in samples.values())
        if written != sum(map(len, rows.values())):
            raise ValueError("incomplete template observations")
        receipt = {
            "schema": "wes_alt2_candidate_template_audit.v1",
            "scope": "exploratory source tumor read geometry at v3.5 primary production-candidate keys",
            "reference": inventory_receipt["reference"],
            "admitted_rows": 0,
            "training_approved": False,
            "policy": {"cap_per_donor": CAP, "hash_order_salt": SALT, "mapq": MIN_MAPQ,
                       "stored_baseq": MIN_BASEQ, "terminal_bases": END_BASES,
                       "excluded_flags": EXCLUDED_FLAGS, "proper_paired_only": True,
                       "template_key": ["read_group", "query_name"], "baq": False,
                       "full_alignment_content_sha256": False},
            "environment": {"python": platform.python_version(), "pysam": pysam.__version__},
            "implementation_sha256": sha256(Path(__file__)),
            "template_review_implementation_sha256": sha256(Path(__file__).with_name("review_wes_alt2_templates.py")),
            "inputs": {"frozen_inputs": inputs_binding, "split_plan": split_binding,
                       "inventory": inventory_binding, "inventory_receipt": receipt_binding, **split_inputs},
            "samples": samples,
            "outputs": {TABLE: {"rows": written, "sha256": sha256(table)}},
        }
        (stage / "receipt.json").write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        if os.path.lexists(args.outdir):
            raise ValueError("output directory must be fresh")
        os.rename(stage, args.outdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--inputs-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, EOFError, KeyError, TypeError, ValueError, csv.Error) as error:
        parser.exit(2, f"candidate template audit failed: {error}\n")


if __name__ == "__main__":
    main()
