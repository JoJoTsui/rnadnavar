#!/usr/bin/env python3
"""Select the bounded hard-negative supplement review probe.

The CLI binds one SHA-256 ledger that authenticates the screened source
nomination universe. The ledger is a JSON object:

    {"reference": "GRCh38",
     "reserved_donors": ["<donor identity>", ...],
     "candidates": [{"sample_id": ..., "donor": ...,
                     "key": ["chr2", 100, "A", "G"],
                     "source_depth": 30,
                     "archive_state": "exact" | "absent" | "unscanned",
                     "omission_reason": "<nonempty string>"}, ...]}

The ledger carries only the screened source nomination universe supplied by
the producer. Fields that measure EvoSomatic hardness or a supervised class
are outside this schema and are rejected as unsupported fields.

Every candidate must name exactly one alias, exactly one donor and one
canonical primary-chromosome SNV with a source depth in the twenty to
thirty-nine stratum. A sample alias maps to exactly one donor, a donor
contributes exactly one bound aliquot, an exact sample allele appears only
once, reserved donors never contribute a row, and every field of the ledger
and of a candidate must be known.

The ranking is frozen before any model scoring. The rank digest of one
candidate is the SHA-256 of the UTF-8 compact JSON array

    ["v35-supplement-review-v1", <sample_id>, <donor>, <key>]

with the key carried as its canonical four-element list. Within each donor
and each depth band, the ascending digest order selects at most two
candidates. The twenty to twenty-nine and the thirty to thirty-nine bands
stay separate, so an empty band stays visible and is reported as such.

The report publishes the bound input hash, the implementation hashes, the
per donor and per band eligible and selected counts including the empty
bands, the exact selected rows with their rank digests, the archive-state
counts and the distinct donor count. The selection admits no label and
authorizes no training.
"""

import argparse
import hashlib
import json
import os
import platform
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import audit_wes_alt2_cohort_low_support as cohort  # noqa: E402

digest = cohort.digest
read_bound = cohort.read_bound
unique_fields = cohort.unique_fields

SCHEMA = "wes_supplement_review_selection.v1"
REFERENCE = "GRCh38"
TRAIN_CHROMOSOMES = tuple(f"chr{index}" for index in range(2, 21))
ARCHIVE_STATES = ("exact", "absent", "unscanned")
LEDGER_FIELDS = ("reference", "reserved_donors", "candidates")
CANDIDATE_FIELDS = ("sample_id", "donor", "key", "source_depth", "archive_state",
                    "omission_reason")
MINIMUM_SOURCE_DEPTH = 20
MAXIMUM_SOURCE_DEPTH = 39
MAX_PER_BAND_PER_DONOR = 2
RANK_PAYLOAD_TAG = "v35-supplement-review-v1"
BANDS = (("20-29", 20, 29), ("30-39", 30, 39))


def band_of(depth):
    """Return the name of the depth band of one source depth."""
    for name, low, high in BANDS:
        if low <= depth <= high:
            return name
    raise ValueError(f"source depth {depth} is outside the screened stratum")


def parse_identity(value, label):
    """Validate one sample or donor identity."""
    if not isinstance(value, str) or not value or value != value.strip():
        raise ValueError(f"expected a nonempty {label} identity")
    return value


def parse_key(raw_key, label):
    """Validate one canonical primary-chromosome SNV key."""
    key = cohort.parse_key(raw_key, label)
    if key[0] not in TRAIN_CHROMOSOMES:
        raise ValueError(f"chromosome {key[0]} is not a primary train chromosome")
    return key


def parse_source_depth(value, label):
    """Validate one integer source depth in the screened stratum."""
    if type(value) is not int:
        raise ValueError(f"expected an integer source_depth for {label}")
    if value < MINIMUM_SOURCE_DEPTH or value > MAXIMUM_SOURCE_DEPTH:
        raise ValueError(f"source_depth {value} is outside the twenty to thirty-nine "
                         f"stratum for {label}")
    return value


def rank_payload(candidate):
    """Return the frozen compact JSON ranking payload of one candidate."""
    return json.dumps([RANK_PAYLOAD_TAG, candidate["sample_id"], candidate["donor"],
                       list(candidate["key"])],
                      separators=(",", ":"), ensure_ascii=False)


def rank_digest(candidate):
    """Return the SHA-256 hex digest of the frozen ranking payload."""
    return hashlib.sha256(rank_payload(candidate).encode("utf-8")).hexdigest()


def parse_ledger(payload):
    """Parse the ledger into validated candidates and reserved donor identities."""
    ledger = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(ledger, dict):
        raise ValueError("expected a ledger object")
    unsupported = sorted(set(ledger) - set(LEDGER_FIELDS))
    if unsupported:
        raise ValueError(f"unsupported ledger field(s) {unsupported}")
    missing = [field for field in LEDGER_FIELDS if field not in ledger]
    if missing:
        raise ValueError(f"missing ledger field(s) {missing}")
    if ledger["reference"] != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")

    reserved_raw = ledger["reserved_donors"]
    if not isinstance(reserved_raw, list) or not reserved_raw:
        raise ValueError("expected a nonempty reserved_donors list")
    reserved_donors = {parse_identity(value, "reserved donor") for value in reserved_raw}

    candidates_raw = ledger["candidates"]
    if not isinstance(candidates_raw, list) or not candidates_raw:
        raise ValueError("expected a nonempty candidates list")

    candidates, aliases, donors, seen = [], {}, {}, set()
    for raw in candidates_raw:
        if not isinstance(raw, dict):
            raise ValueError("expected candidate objects")
        unsupported = sorted(set(raw) - set(CANDIDATE_FIELDS))
        if unsupported:
            raise ValueError(f"unsupported candidate field(s) {unsupported}")
        missing = [field for field in CANDIDATE_FIELDS if field not in raw]
        if missing:
            raise ValueError(f"missing candidate field(s) {missing}")

        sample_id = parse_identity(raw["sample_id"], "sample")
        donor = parse_identity(raw["donor"], "donor")
        key = parse_key(raw["key"], f"candidate {sample_id}")
        source_depth = parse_source_depth(raw["source_depth"], f"candidate {sample_id}")
        archive_state = raw["archive_state"]
        if archive_state not in ARCHIVE_STATES:
            raise ValueError(f"expected an archive_state in {list(ARCHIVE_STATES)} for "
                             f"candidate {sample_id}")
        omission_reason = raw["omission_reason"]
        if not isinstance(omission_reason, str) or not omission_reason.strip():
            raise ValueError(f"expected a nonempty omission_reason for candidate {sample_id}")

        label = f"candidate {sample_id} at {list(key)}"
        if donor in reserved_donors:
            raise ValueError(f"reserved donor {donor} appears in the ledger")
        if aliases.setdefault(sample_id, donor) != donor:
            raise ValueError(f"alias {sample_id} maps to multiple donors")
        if donors.setdefault(donor, sample_id) != sample_id:
            raise ValueError(f"donor {donor} contributes multiple aliquots")
        if (sample_id, key) in seen:
            raise ValueError(f"duplicate sample-allele key for {sample_id} at {list(key)}")
        seen.add((sample_id, key))

        candidates.append({"sample_id": sample_id, "donor": donor, "key": key,
                           "source_depth": source_depth, "archive_state": archive_state,
                           "omission_reason": omission_reason})

    return candidates, reserved_donors


def select(candidates):
    """Select the bounded probe and return the selected rows with the strata."""
    by_stratum = {}
    for candidate in candidates:
        by_stratum.setdefault((candidate["donor"], band_of(candidate["source_depth"])),
                               []).append(candidate)

    selected = []
    for (donor, band), members in by_stratum.items():
        ordered = sorted(members, key=lambda item: (rank_digest(item), item["sample_id"],
                                                    list(item["key"])))
        for rank, candidate in enumerate(ordered[:MAX_PER_BAND_PER_DONOR], start=1):
            row = dict(candidate)
            row["band"] = band
            row["rank"] = rank
            row["rank_digest"] = rank_digest(candidate)
            row["rank_payload"] = rank_payload(candidate)
            row["label_admitted"] = False
            row["training_authorized"] = False
            selected.append(row)

    selected.sort(key=lambda item: (item["donor"], item["band"], item["rank"]))
    return selected, by_stratum


def summarize(candidates, selected, by_stratum):
    """Summarize the eligible and selected counts per donor and per depth band."""
    donors = sorted({candidate["donor"] for candidate in candidates})
    per_donor = {}
    for donor in donors:
        bands = {}
        for name, _low, _high in BANDS:
            members = by_stratum.get((donor, name), [])
            chosen = sum(1 for row in selected if row["donor"] == donor
                         and row["band"] == name)
            bands[name] = {"eligible": len(members), "selected": chosen,
                           "eligible_not_selected": len(members) - chosen,
                           "unfilled_slots": MAX_PER_BAND_PER_DONOR - chosen,
                           "empty": len(members) == 0}
        per_donor[donor] = {"bands": bands,
                            "eligible": sum(value["eligible"] for value in bands.values()),
                            "selected": sum(value["selected"] for value in bands.values())}
    archive_states = {state: sum(1 for row in selected if row["archive_state"] == state)
                      for state in ARCHIVE_STATES}
    return {
        "donors": donors,
        "distinct_donors": len(donors),
        "per_donor": per_donor,
        "eligible_candidates": len(candidates),
        "rows_selected": len(selected),
        "exact_archive_rows_selected": archive_states["exact"],
        "archive_states": archive_states,
    }


def build(args):
    """Bind the ledger and select the bounded review probe."""
    payload, binding = read_bound(args.ledger, args.ledger_sha256)
    candidates, reserved_donors = parse_ledger(payload)
    selected, by_stratum = select(candidates)
    counts = summarize(candidates, selected, by_stratum)
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": "bounded hard-negative supplement review selection",
        "study": "selection only; no model scoring, no label admission, no training "
                 "authorization, no independent truth claim",
        "inputs": {"ledger": binding},
        "implementation": {
            "script_sha256": digest(Path(__file__).read_bytes()),
            "shared_helper_sha256": digest(Path(cohort.__file__).read_bytes()),
        },
        "runtime": {"python": platform.python_version()},
        "policy": {
            "primary_train_chromosomes": list(TRAIN_CHROMOSOMES),
            "depth_bands": [{"name": name, "low": low, "high": high}
                            for name, low, high in BANDS],
            "maximum_per_band_per_donor": MAX_PER_BAND_PER_DONOR,
            "rank_algorithm": "sha256 of the UTF-8 compact JSON array "
                              "[tag, sample_id, donor, key], ascending",
            "rank_payload_tag": RANK_PAYLOAD_TAG,
            "ranking_is_model_free": True,
            "archive_states": list(ARCHIVE_STATES),
            "reserved_donors_excluded": sorted(reserved_donors),
            "one_bound_aliquot_per_donor": True,
            "unsupported_fields_rejected": True,
        },
        "counts": counts,
        "selected": selected,
        "totals": {
            "eligible_candidates": counts["eligible_candidates"],
            "rows_selected": counts["rows_selected"],
            "distinct_donors": counts["distinct_donors"],
            "exact_archive_rows_selected": counts["exact_archive_rows_selected"],
        },
        "label_admitted": False,
        "training_authorized": False,
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("supplement review output directory must be fresh")
    result = build(args)
    with tempfile.TemporaryDirectory(prefix=".supplement-review-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("supplement review output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError) as error:
        parser.exit(2, f"supplement review selection failed: {error}\n")


if __name__ == "__main__":
    main()
