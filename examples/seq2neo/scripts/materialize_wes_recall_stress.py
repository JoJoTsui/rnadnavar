"""Materialize seeded whole-template tumor draws from a bounded WES slice."""

from hashlib import sha256
import json
import os
from pathlib import Path

import pysam

from review_wes_alt2_templates import template_observations


SEED = "v35-recall-stress-v1"
DEPTH = 24
ALT_TARGET = 2
ARMS = ("random", "conditioned")


def digest(parts):
    return sha256(json.dumps(parts, separators=(",", ":"), ensure_ascii=True).encode()).hexdigest()


def _validate_selection_overrides(depth, seed):
    if type(depth) is not int or depth < ALT_TARGET:
        raise ValueError("depth must be an integer >= ALT_TARGET")
    if not isinstance(seed, str) or not seed:
        raise ValueError("seed must be a nonempty string")


def choose(annotations, panel, key, arm, *, depth=DEPTH, seed=SEED):
    """Return an exact size draw over (read group, name) template identities."""
    _validate_selection_overrides(depth, seed)
    if arm not in ARMS or len(annotations) < depth:
        raise ValueError(f"invalid arm or insufficient templates for {panel} {key}: {arm}")
    ordered = sorted(annotations, key=lambda identity: digest((seed, panel, key, arm, identity)))
    if arm == "random":
        return frozenset(ordered[:depth])
    alts = [item for item in ordered if annotations[item]]
    others = [item for item in ordered if not annotations[item]]
    if len(alts) < ALT_TARGET or len(others) < depth - ALT_TARGET:
        raise ValueError(f"insufficient ALT or non-ALT templates for {panel} {key}")
    return frozenset(alts[:ALT_TARGET] + others[:depth - ALT_TARGET])


def materialize(panel, keys, baseline, baseline_index, destinations, *, depth=DEPTH, seed=SEED):
    """Filter pre-sliced coordinate BAM records by whole-template identity."""
    _validate_selection_overrides(depth, seed)
    if destinations.keys() != set(ARMS):
        raise ValueError("expected one destination for each perturbed arm")
    paths = {Path(path).resolve() for path in destinations.values()}
    if len(paths) != len(ARMS) or any(os.path.lexists(path) for path in destinations.values()):
        raise ValueError("perturbed outputs must be distinct and fresh")

    removed = {arm: set() for arm in ARMS}
    seen = set()
    rows = []
    with pysam.AlignmentFile(str(baseline), "rb", index_filename=str(baseline_index),
                             require_index=True) as source:
        for key in keys:
            chrom, pos, _, alt = key
            observations = template_observations(source, chrom, pos - 1)
            support = {identity: any(obs[0] == alt for obs in records)
                       for identity, records in observations.items()}
            if seen.intersection(support):
                raise ValueError(f"draw template shared by target loci in {panel}: {key}")
            seen.update(support)
            row = {"key": key, "unchanged": {"templates": len(support), "alt": sum(support.values())}}
            for arm in ARMS:
                selected = choose(support, panel, key, arm, depth=depth, seed=seed)
                removed[arm].update(support.keys() - selected)
                row[arm] = {"templates": len(selected), "alt": sum(support[k] for k in selected),
                            "selection_sha256": digest(sorted(digest(k) for k in selected))}
            rows.append(row)

        counts = {}
        for arm in ARMS:
            written = removed_records = 0
            source.reset()
            with pysam.AlignmentFile(str(destinations[arm]), "wb", template=source) as target:
                for read in source.fetch(until_eof=True):
                    group = read.get_tag("RG") if read.has_tag("RG") else None
                    if (group, read.query_name) in removed[arm]:
                        removed_records += 1
                    else:
                        target.write(read)
                        written += 1
            counts[arm] = {"written": written, "removed": removed_records}
    return {"rows": rows, "records": counts}
