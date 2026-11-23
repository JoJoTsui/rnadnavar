#!/usr/bin/env python3
"""Compare original DeepSomatic source Somatic SNVs with cohort labels and cache.

The comparison binds one SHA-256 ledger and reports the exact difference
between the original source Somatic SNVs, the approved cohort labels and the
current EvoSomatic cache training index, split by the original donor pool.

The ledger is a JSON object with a GRCh38 reference and one row per source
VCF Somatic SNV. Each row carries the sample alias, the biological patient,
the exact allele key [contig, 1-based POS, REF, ALT], the pool (train or
held), the approved label (Somatic, Germline, Reference or null), the cache
state (measured, outside_split or unmeasured), the cache label (the same
label values or null), the raw state (measured or unmeasured) and the raw
label list (unique labels).

Every frame field is required. A deliberate null is allowed where the
specification admits one (an unknown approved label, a cache label outside a
measured cache state) and is never confused with an absent field. Exact
sample-allele keys are unique. A sample alias carries one patient and one
pool identity. Outside-split and unmeasured cache states require a null
cache label. An unmeasured raw state requires an empty raw-label list. A
measured raw state with an empty list means no exact decoded record on the
scanned shards; it is an observed absence and is never classified as
Reference.

The report publishes, per pool, row, sample and unique patient totals and
the same totals by approved label, cache state, cache label, raw state, raw
label set and joint outcome. It measures the source positives that fall
outside the exact approved Somatic set and, separately, the source positives
with no exact cache Somatic membership, both keyed by sample alias and exact
allele key. Differences are exact and deterministic.

No training is authorized, no label is mutated and the report is exploratory.
"""

import argparse
import hashlib
import json
import os
import platform
import tempfile
from pathlib import Path

SCHEMA = "wes_deepsomatic_representation.v1"
REFERENCE = "GRCh38"
POOLS = ("train", "held")
LABELS = ("Somatic", "Germline", "Reference")
CACHE_STATES = ("measured", "outside_split", "unmeasured")
RAW_STATES = ("measured", "unmeasured")
NULL_LABEL = "null"
NO_LABELS = "(none)"
BASES = ("A", "C", "G", "T")
ROW_FIELDS = ("sample_id", "patient_id", "key", "pool", "approved_label",
              "cache_state", "cache_label", "raw_state", "raw_labels")


def digest(payload):
    """Return the SHA-256 hex digest of one byte payload."""
    return hashlib.sha256(payload).hexdigest()


def read_bound(path, expected):
    """Read one bound input and verify its declared SHA-256."""
    payload = Path(path).read_bytes()
    sha256 = digest(payload)
    if sha256 != expected:
        raise ValueError(f"checksum mismatch for {path}")
    return payload, {"path": str(path), "size": len(payload), "sha256": sha256}


def unique_fields(pairs):
    """Reject a repeated JSON field name."""
    result = {}
    for name, value in pairs:
        if name in result:
            raise ValueError(f"duplicate JSON field {name!r}")
        result[name] = value
    return result


def parse_identity(value, label):
    """Validate one sample or patient identity."""
    if not isinstance(value, str) or not value:
        raise ValueError(f"expected a nonempty {label} identity")
    return value


def parse_key(raw_key):
    """Validate one canonical chr-prefixed SNV allele key."""
    if not isinstance(raw_key, list) or len(raw_key) != 4:
        raise ValueError(f"expected a four-element allele key, found {raw_key!r}")
    chrom, position, ref, alt = raw_key
    if not isinstance(chrom, str) or not chrom.startswith("chr") or len(chrom) < 4:
        raise ValueError(f"expected a canonical chr-prefixed contig, found {chrom!r}")
    if type(position) is not int or position < 1:
        raise ValueError(f"expected a 1-based position, found {position!r}")
    if ref not in BASES or alt not in BASES or ref == alt:
        raise ValueError(f"expected a canonical SNV, found {raw_key!r}")
    return (chrom, position, ref, alt)


def parse_label(value, field, *, allow_null):
    """Validate one label field, allowing a deliberate null when permitted."""
    if value is None:
        if allow_null:
            return None
        raise ValueError(f"expected a {field} label in {list(LABELS)}, found null")
    if value not in LABELS:
        raise ValueError(f"expected a {field} label in {list(LABELS)}, found {value!r}")
    return value


def parse_row(row):
    """Validate one ledger row and return its canonical form."""
    if not isinstance(row, dict):
        raise ValueError("expected ledger row objects")
    for field in ROW_FIELDS:
        if field not in row:
            raise ValueError(f"missing required field {field}")
    sample_id = parse_identity(row["sample_id"], "sample")
    patient_id = parse_identity(row["patient_id"], "patient")
    key = parse_key(row["key"])
    pool = row["pool"]
    if pool not in POOLS:
        raise ValueError(f"expected a pool in {list(POOLS)}, found {pool!r}")
    approved_label = parse_label(row["approved_label"], "approved",
                                 allow_null=True)
    cache_state = row["cache_state"]
    if cache_state not in CACHE_STATES:
        raise ValueError(f"expected a cache state in {list(CACHE_STATES)}, "
                         f"found {cache_state!r}")
    cache_label = parse_label(row["cache_label"], "cache", allow_null=True)
    if cache_state != "measured" and cache_label is not None:
        raise ValueError(f"expected a null cache label for cache state "
                         f"{cache_state!r}")
    raw_state = row["raw_state"]
    if raw_state not in RAW_STATES:
        raise ValueError(f"expected a raw state in {list(RAW_STATES)}, "
                         f"found {raw_state!r}")
    raw_labels = row["raw_labels"]
    if not isinstance(raw_labels, list):
        raise ValueError("expected a raw label list")
    seen = set()
    for label in raw_labels:
        parse_label(label, "raw", allow_null=False)
        if label in seen:
            raise ValueError(f"duplicate raw label {label!r}")
        seen.add(label)
    if raw_state == "unmeasured" and raw_labels:
        raise ValueError("expected an empty raw label list for an unmeasured "
                         "raw state")
    return {"sample_id": sample_id, "patient_id": patient_id, "key": key,
            "pool": pool, "approved_label": approved_label,
            "cache_state": cache_state, "cache_label": cache_label,
            "raw_state": raw_state, "raw_labels": tuple(raw_labels)}


def parse_ledger(payload):
    """Parse the bound ledger into validated rows."""
    ledger = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(ledger, dict):
        raise ValueError("expected a ledger object")
    if ledger.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")
    raw_rows = ledger.get("rows")
    if not isinstance(raw_rows, list) or not raw_rows:
        raise ValueError("expected a nonempty ledger row list")
    rows, samples, patient_pools, keys = [], {}, {}, set()
    for raw_row in raw_rows:
        row = parse_row(raw_row)
        identity = samples.setdefault(row["sample_id"],
                                      (row["patient_id"], row["pool"]))
        if identity[0] != row["patient_id"]:
            raise ValueError(f"conflicting patient identity for sample "
                             f"{row['sample_id']}")
        if identity[1] != row["pool"]:
            raise ValueError(f"conflicting pool identity for sample "
                             f"{row['sample_id']}")
        if patient_pools.setdefault(row["patient_id"], row["pool"]) != row["pool"]:
            raise ValueError(f"conflicting pool for patient {row['patient_id']}")
        if (row["sample_id"], row["key"]) in keys:
            raise ValueError(f"duplicate sample-allele key for {row['sample_id']} "
                             f"at {list(row['key'])}")
        keys.add((row["sample_id"], row["key"]))
        rows.append(row)
    return rows


def label_name(value):
    """Render one label value as a stable report key."""
    return NULL_LABEL if value is None else value


def raw_label_set_name(row):
    """Render the raw label set of one row as a stable report key."""
    labels = "+".join(sorted(row["raw_labels"])) if row["raw_labels"] else NO_LABELS
    return f"{row['raw_state']}:{labels}"


def joint_outcome_name(row):
    """Render the joint outcome of one row as a stable report key."""
    return (f"approved={label_name(row['approved_label'])}"
            f"|cache_state={row['cache_state']}"
            f"|cache_label={label_name(row['cache_label'])}"
            f"|raw={raw_label_set_name(row)}")


def bucket(rows, name):
    """Return row and unique patient totals for one named bucket."""
    totals = {}
    for row in rows:
        entry = totals.setdefault(name(row), {"rows": 0, "patients": 0,
                                               "_patients": set()})
        entry["rows"] += 1
        entry["_patients"].add(row["patient_id"])
    for entry in totals.values():
        entry["patients"] = len(entry.pop("_patients"))
    return totals


def summarize_pool(rows):
    """Summarize one pool by rows, samples, patients and every label view."""
    patients = {row["patient_id"] for row in rows}
    return {
        "rows": len(rows),
        "samples": len({row["sample_id"] for row in rows}),
        "patients": len(patients),
        "approved_labels": bucket(rows, lambda row: label_name(row["approved_label"])),
        "cache_states": bucket(rows, lambda row: row["cache_state"]),
        "cache_labels": bucket(rows, lambda row: label_name(row["cache_label"])),
        "raw_states": bucket(rows, lambda row: row["raw_state"]),
        "raw_label_sets": bucket(rows, raw_label_set_name),
        "joint_outcomes": bucket(rows, joint_outcome_name),
    }


def sort_key(row):
    """Return the deterministic ordering key of one exact row."""
    chrom, position, ref, alt = row["key"]
    return (row["sample_id"], chrom, position, ref, alt)


def exact_keys(rows):
    """Render exact sample and allele keys for a set of rows."""
    return [{"sample_id": row["sample_id"], "key": list(row["key"])}
            for row in sorted(rows, key=sort_key)]


def difference_block(rows):
    """Summarize one difference set with rows, patients and exact keys."""
    return {"rows": len(rows),
            "patients": len({row["patient_id"] for row in rows}),
            "keys": exact_keys(rows)}


def differences(rows):
    """Measure the source positives outside approved and outside cache Somatic."""
    outside_approved = [row for row in rows if row["approved_label"] != "Somatic"]
    cache_measured = [row for row in rows if row["cache_state"] == "measured"]
    no_cache_somatic = [row for row in cache_measured if row["cache_label"] != "Somatic"]
    pairs = {}
    for row in cache_measured:
        name = f"{label_name(row['approved_label'])}|{label_name(row['cache_label'])}"
        pairs[name] = pairs.get(name, 0) + 1
    return {
        "denominators": {
            "rows": len(rows),
            "samples": len({row["sample_id"] for row in rows}),
            "patients": len({row["patient_id"] for row in rows}),
            "approved_somatic_rows": sum(1 for row in rows
                                         if row["approved_label"] == "Somatic"),
            "cache_measured_rows": len(cache_measured),
            "cache_somatic_rows": sum(1 for row in rows
                                      if row["cache_state"] == "measured"
                                      and row["cache_label"] == "Somatic"),
        },
        "outside_approved_somatic": difference_block(outside_approved),
        "measured_no_cache_somatic": difference_block(no_cache_somatic),
        "approved_vs_cache_label": dict(sorted(pairs.items())),
    }


def build(args):
    """Bind the ledger and reconcile the comparison."""
    payload, binding = read_bound(args.ledger, args.ledger_sha256)
    rows = parse_ledger(payload)
    pools = {pool: summarize_pool([row for row in rows if row["pool"] == pool])
             for pool in POOLS}
    for pool in POOLS:
        pool_rows = [row for row in rows if row["pool"] == pool]
        pools[pool]["differences"] = differences(pool_rows)
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": {
            "study": "original DeepSomatic source Somatic SNVs reconciled with "
                     "approved cohort labels and the current EvoSomatic cache "
                     "training index",
            "training_authorized": False,
            "label_mutated": False,
            "exploratory_only": True,
            "independent_truth_claimed": False,
        },
        "study": "descriptive exact comparison; no training authorization, no "
                 "label mutation, no independent truth claim",
        "inputs": {"ledger": binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "pools": list(POOLS),
            "labels": list(LABELS),
            "cache_states": list(CACHE_STATES),
            "raw_states": list(RAW_STATES),
            "required_row_fields": list(ROW_FIELDS),
            "extra_fields_ignored": True,
            "null_labels_allowed_for": ["approved_label", "cache_label"],
            "cache_label_null_required_for": ["outside_split", "unmeasured"],
            "raw_labels_empty_required_for": ["unmeasured"],
            "approved_vs_cache_label_scope": "measured cache rows",
            "measured_raw_empty_list": "observed absence of an exact decoded "
                                       "record on the scanned shards, never "
                                       "classified as Reference",
            "key_form": "[chr-prefixed contig, 1-based POS, REF, ALT]",
            "difference_definitions": {
                "outside_approved_somatic": "source rows whose approved label "
                                            "is not Somatic",
                "measured_no_cache_somatic": "source rows with a measured cache "
                                             "state and a cache label that is "
                                             "not Somatic",
            },
            "difference_key_form": "sample alias plus exact allele key",
        },
        "pools": pools,
        "rows": [{"sample_id": row["sample_id"], "patient_id": row["patient_id"],
                  "key": list(row["key"]), "pool": row["pool"],
                  "approved_label": row["approved_label"],
                  "cache_state": row["cache_state"],
                  "cache_label": row["cache_label"],
                  "raw_state": row["raw_state"],
                  "raw_labels": list(row["raw_labels"])}
                 for row in sorted(rows, key=sort_key)],
        "totals": {"rows": len(rows),
                   "samples": len({row["sample_id"] for row in rows}),
                   "patients": len({row["patient_id"] for row in rows})},
        "differences": differences(rows),
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("deepsomatic representation output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".deepsomatic-representation-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("deepsomatic representation output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        parser.exit(2, f"deepsomatic representation comparison failed: {error}\n")


if __name__ == "__main__":
    main()
