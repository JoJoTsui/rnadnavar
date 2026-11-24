#!/usr/bin/env python3
"""Select and apply the approved weak-label gate to cohort disagreements."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from freeze_wes_alt2_expansion import exact_index
from package_wes_weak_reference import atomic_json, weak_reference_reason


SCORES_SHA = "eaea2ba360adf66ae598c34ff279e7d0551e29ae916cee883d87a15ed07c1653"
REF = "workflow_RefCall_raw_class_zero_omission"
GERMLINE = "workflow_GERMLINE_unapproved_nomination"


def strict_alt2(row):
    tumor, normal = row["native_pre_cap"][:2]
    return 20 <= tumor[0] <= 39 and tumor[2] == 2 and normal[0] >= 20 and normal[2] == 0


def balanced_subset(rows, cap=4):
    def rank(row):
        identity = json.dumps((row["sample_id"], row["key"]), separators=(",", ":")).encode()
        return sha256(identity).digest()

    groups = defaultdict(list)
    for row in rows:
        groups[row["donor_id"]].append(row)
    return [row for _, values in sorted(groups.items()) for row in sorted(values, key=rank)[:cap]]


def select(rows):
    disagreements = [row for row in rows if row["prediction"] == "Somatic"]
    if Counter(row["nomination"] for row in disagreements) != {REF: 537, GERMLINE: 21}:
        raise ValueError("frozen disagreement frame does not reconcile")
    reference = [row for row in disagreements if row["nomination"] == REF]
    strict = [row for row in reference if strict_alt2(row)]
    remainder = balanced_subset([row for row in reference if not strict_alt2(row)])
    germline = [row for row in disagreements if row["nomination"] == GERMLINE]
    selected = [{**row, "review_lane": lane} for lane, candidates in (
        ("strict_RefCall_ALT2", strict), ("broader_RefCall_balanced", remainder),
        ("Germline_disagreement", germline),
    ) for row in candidates]
    exact_index(selected)
    if any(row["training_target"] is not None or row["biological_target"] is not None for row in selected):
        raise ValueError("preexisting label in the review frame")
    return selected


def weak_outcome(row, exact_reference_pairs, older_index, rna_alt):
    if row["nomination"] != REF:
        return "germline_review_only"
    tumor, normal = row["native_pre_cap"][:2]
    exact = exact_reference_pairs is not None and tuple(exact_reference_pairs[1:]) == (2, 2, 0, 2)
    return weak_reference_reason(
        tumor, normal, all_discordant=exact,
        raw_alt_templates=2, reciprocal_discordant_templates=2 if exact else 0,
        older_index=older_index, rna_alt=rna_alt,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.scores.resolve() == args.output.resolve():
        parser.error("output must differ from the input scores")
    payload = args.scores.read_bytes()
    if sha256(payload).hexdigest() != SCORES_SHA:
        raise ValueError("10k score table differs from frozen bytes")
    rows = [json.loads(line) for line in payload.splitlines()]
    if len(exact_index(rows)) != 10894:
        raise ValueError("wrong candidate-frame size")
    selected = select(rows)
    atomic_json(args.output, {"source_sha256": SCORES_SHA,
                              "counts": dict(Counter(row["review_lane"] for row in selected)),
                              "rows": selected})


if __name__ == "__main__":
    main()
