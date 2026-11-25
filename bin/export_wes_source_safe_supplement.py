#!/usr/bin/env python3
"""Publish a GRCh38 SNV supplement with group-wide frozen novelty receipts."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import numpy as np

from package_wes_weak_reference import atomic_json


FIT = "candidate_training_pool"
BASES = set("ACGT")
CHROM = re.compile(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)")


def read_bound(path, receipts, expected=None):
    data = path.read_bytes()
    actual = sha256(data).hexdigest()
    if (expected is not None and actual != expected) or receipts.setdefault(str(path), actual) != actual:
        raise ValueError(f"source checksum differs: {path}")
    return data


def load_json(path, receipts, expected=None):
    return json.loads(read_bound(path, receipts, expected))


def bind_groups(roster, linkage):
    aliases = {row["sample_id"]: row for row in roster["aliases"]}
    groups = linkage["donor_and_source_linked_alias_groups"]
    members = [alias for group in groups for alias in group]
    if not (len(members) == len(set(members)) == len(aliases) == len(roster["aliases"])):
        raise ValueError("linkage does not partition the roster")
    if set(members) != aliases.keys():
        raise ValueError("linkage and roster contain different aliases")
    by_alias = {}
    donor_group = {}
    for group in groups:
        if not group:
            raise ValueError("empty source group")
        identity = tuple(sorted(group))
        roles = {aliases[alias]["pilot_role"] for alias in group}
        if len(roles) != 1 or not roles <= {FIT, "evaluation_only"}:
            raise ValueError(f"invalid or mixed pilot roles for {identity}")
        for alias in group:
            donor = aliases[alias]["donor_id"]
            if donor_group.setdefault(donor, identity) != identity:
                raise ValueError(f"donor spans source groups: {donor}")
            by_alias[alias] = identity
    return aliases, by_alias


def bind_canonical(samples, aliases, groups):
    """Require precisely one selected sequence view for every official fit group."""
    expected = {group for alias, group in groups.items() if aliases[alias]["pilot_role"] == FIT}
    selected = {}
    if samples["reference"] != "GRCh38":
        raise ValueError("canonical roster reference differs")
    for row in samples["samples"]:
        alias = row["canonical_alias"]
        group = tuple(row["source_group"])
        if groups.get(alias) != group or group not in expected or group in selected:
            raise ValueError(f"invalid canonical sample: {alias}")
        selected[group] = alias
    if selected.keys() != expected:
        raise ValueError("canonical roster does not cover the complete fit pool")
    return selected


def choose_rows(rows):
    """Choose a stable representative of each unblocked, consistently labeled identity."""
    by_identity = defaultdict(list)
    decisions = {}
    for identity, row_id, target, blocked in rows:
        if row_id in decisions:
            raise ValueError(f"duplicate input identity: {row_id}")
        decisions[row_id] = "ineligible"
        by_identity[identity].append((row_id, target, blocked))
    for group in by_identity.values():
        targets = {target for _, target, _ in group if target is not None}
        eligible = sorted(row_id for row_id, target, blocked in group if not blocked and target is not None)
        for index, row_id in enumerate(eligible):
            decisions[row_id] = "conflict" if len(targets) > 1 else "duplicate" if index else "selected"
    return decisions


def snv_key(value):
    chrom, pos, ref, alt = value
    if not (isinstance(chrom, str) and CHROM.fullmatch(chrom) and type(pos) is int and pos > 0
            and ref in BASES and alt in BASES and ref != alt):
        raise ValueError(f"expected a normalized primary-contig SNV: {value}")
    return chrom, pos, ref, alt


def frozen_matches(cache_path, cache, wanted, receipts):
    sources = {row["sample_id"]: row for row in cache["sources"]}
    required = {alias for group in wanted for alias in group}
    if not required <= sources.keys():
        raise ValueError("linked alias is missing from the frozen cohort")
    if set(cache["indices"]) != {"train", "valid", "test"}:
        raise ValueError("expected all three frozen partitions")
    shards = defaultdict(dict)
    for split, digest in cache["indices"].items():
        data = load_json(cache_path.parent / split / "index_manifest.json", receipts, digest)
        if data["split"] != split:
            raise ValueError("incorrect partition identity")
        for row in data["shards"]:
            alias, key = row["sample_id"], row["relative_path"]
            if alias in required:
                if key in shards[alias] or row["source_fingerprint"] != sources[alias]["fingerprint"]:
                    raise ValueError(f"invalid frozen shard binding: {alias}/{key}")
                shards[alias][key] = (split, row)
    matches = defaultdict(set)
    for group, by_chrom in wanted.items():
        for alias in group:
            source = sources[alias]
            base = Path(source["path"]) / "common_metadata"
            manifest = load_json(base / "manifest.json", receipts, source["common_metadata_manifest_sha256"])
            entries = {row["path"]: row for row in manifest["shards"]}
            if len(entries) != len(manifest["shards"]) or entries.keys() != shards[alias].keys():
                raise ValueError(f"source and split indexes disagree: {alias}")
            for key, entry in entries.items():
                chrom = entry["chrom"]
                if chrom not in by_chrom:
                    continue
                split, shard = shards[alias][key]
                path = base / key / "sites.npy"
                if shard["common_metadata_path"] != f"common_metadata/{key}" or entry["sites"] != shard["sites"]:
                    raise ValueError(f"source and split shard sizes disagree: {path}")
                payload = read_bound(path, receipts, entry["files"]["sites.npy"]["sha256"])
                sites = np.load(BytesIO(payload), allow_pickle=False)
                if len(sites) != shard["sites"] or not (sites["chrom"] == chrom.encode()).all():
                    raise ValueError(f"invalid cache allele shard: {path}")
                wanted_keys = by_chrom[chrom]
                offsets = [allele[1] - 1 for allele in wanted_keys]
                for prefix in ("", "raw_"):
                    pos = prefix + "pos"
                    for row in sites[np.isin(sites[pos], offsets)]:
                        allele = (chrom, int(row[pos]) + 1, row[prefix + "ref"].decode(), row[prefix + "alt"].decode())
                        if allele in wanted_keys:
                            matches[group, allele].add((alias, split))
    return matches


def classify(rows, aliases, groups, matches, canonical):
    keyed = []
    proposals = defaultdict(set)
    for row in rows:
        alias, allele = row["sample_id"], snv_key(row["key"])
        group = groups[alias]
        blocked = canonical.get(group) != alias or bool(matches.get((group, allele)))
        target = row["weak_target"]
        keyed.append(((group, allele), row["row_id"], target, blocked))
        if target is not None:
            proposals[group, allele].add(target)
    decisions = choose_rows(keyed)
    ledger, selected = [], []
    for row, ((group, allele), row_id, weak, blocked) in zip(rows, keyed, strict=True):
        hits = sorted(matches.get((group, allele), ()))
        reason = "no_qualified_target" if weak is None else decisions[row_id]
        if blocked:
            if hits:
                reason = "frozen_overlap"
            elif aliases[row["sample_id"]]["pilot_role"] != FIT:
                reason = "evaluation_only"
            else:
                reason = "noncanonical_sample"
        ledger.append({
            "row_id": row_id, "sample_id": row["sample_id"], "key": allele, "source_group": group,
            "outcome": reason, "frozen_hits": hits, "proposed_weak_target": weak,
            "conflicting_weak_targets": len(proposals[group, allele]) > 1,
            "training_target": None, "biological_target": None,
        })
        if reason == "selected":
            selected.append({**row, "source_group": group, "training_target": None,
                             "biological_target": None, "weak_weight": 1})
    return sorted(ledger, key=lambda row: row["row_id"]), sorted(selected, key=lambda row: row["row_id"])


def verify_features(selected, receipts):
    checked = {}
    used = set()
    for row in selected:
        path = Path(row["feature_file"]).resolve()
        prefix = row["feature_array_prefix"]
        expected = row["feature_sha256"]
        identity = expected, prefix
        if identity in used:
            raise ValueError(f"shared feature identity: {path}/{prefix}")
        used.add(identity)
        if path not in checked:
            content = read_bound(path, receipts, expected)
            with ZipFile(BytesIO(content)) as archive:
                checked[path] = set(archive.namelist())
        if receipts[str(path)] != expected or f"{prefix}.precap.npy" not in checked[path]:
            raise ValueError(f"invalid feature receipt: {path}/{prefix}")


def main():
    parser = ArgumentParser(description=__doc__)
    for field in ("inputs", "roster", "linkage", "cache", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--canonical-roster", type=Path, required=True)
    parser.add_argument("--canonical-roster-sha256", required=True)
    parser.add_argument("--inputs-sha256", required=True, help="SHA-256 of the trusted, qualified intake")
    parser.add_argument("--linkage-sha256", required=True)
    parser.add_argument("--cache-sha256", required=True)
    args = parser.parse_args()
    receipts = {}
    args.output = args.output.resolve()
    paths = [path.absolute() for path in (args.inputs, args.roster, args.linkage, args.cache)]
    if args.output.exists() or args.output in paths:
        parser.error("output must be a new JSON path")
    inputs_path, roster_path, linkage_path, cache_path = paths
    linkage = load_json(linkage_path, receipts, args.linkage_sha256)
    roster = load_json(roster_path, receipts, linkage["source_sha256"][str(roster_path)])
    cache = load_json(cache_path, receipts, args.cache_sha256)
    aliases, groups = bind_groups(roster, linkage)
    canonical = bind_canonical(load_json(args.canonical_roster, receipts, args.canonical_roster_sha256), aliases, groups)
    payload = load_json(inputs_path, receipts, args.inputs_sha256)
    if payload["reference"] != "GRCh38":
        raise ValueError("unsupported reference")
    if not payload["source_sha256"]:
        raise ValueError("trusted intake must name its qualifying source packets")
    for filename, digest in payload["source_sha256"].items():
        read_bound(Path(filename), receipts, digest)
    rows = payload["records"]
    wanted = defaultdict(lambda: defaultdict(set))
    for row in rows:
        key = snv_key(row["key"])
        wanted[groups[row["sample_id"]]][key[0]].add(key)
        target = row["weak_target"]
        if row["training_target"] is not None or row.get("biological_target") is not None:
            raise ValueError("unexpected default target")
        if target is not None and (type(target) is not int or target not in (0, 1)
                                  or not row["feature_array_prefix"]):
            raise ValueError("invalid opt-in target or feature binding")
    checks = frozen_matches(cache_path, cache, wanted, receipts)
    ledger, selected = classify(rows, aliases, groups, checks, canonical)
    verify_features(selected, receipts)
    atomic_json(args.output, {"schema": "source_safe_weak_snv_supplement_v2", "reference": "GRCh38",
                              "python": sys.version.split()[0], "numpy": np.__version__,
                              "source_sha256": receipts, "ledger": ledger, "records": selected,
                              "counts": dict(Counter(row["outcome"] for row in ledger)),
                              "new_hard_labels": 0})


if __name__ == "__main__":
    main()
