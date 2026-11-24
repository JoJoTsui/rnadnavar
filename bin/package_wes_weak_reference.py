#!/usr/bin/env python3
"""Package explicitly scoped weak Reference controls from archived WES evidence."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from tempfile import NamedTemporaryFile


POLICY = "exploratory_dna_only_reciprocal_mate_disagreement_v1"
PINS = {
    "mixed-native-model-test-manifest.json": "b2438c2fd2f059172793974ec47ada06dd6ca0bb26d8b3da15fb982ba586fab8",
    "mixed-full-report.json": "86a730be1cc282dd63f54455ed9496e93761a6d130d8987ffc58d91d4ceadb8f",
    "mixed-full-diagnostic-panel.json": "ebfb6d30636db573a17747e5b9483bc43d7f1565f3871ad2188db2ebcf03e414",
    "mixed-full-frame.json": "cb7fdf7630a5fd2b6b2f247221ee467027777abc720e122e6bc753735715f6e0",
    "mixed-template/review-leads.json": "808f273aba16a58b13f19a6eb22dea453878e25f5112c231fce95dbbb17f374d",
    "novelty.json": "d040a96a1bfad364b565742f08a845d83162328eeb0d29d165e48134528cad60",
}
EXISTING_TEST_SHA = "705b3edcc9db3298ed1c6fe51d27f78df3c90672f653abfc709ab0912a71e6e9"


def weak_reference_reason(tumor, normal, *, all_discordant, raw_alt_templates,
                          reciprocal_discordant_templates, older_index, rna_alt):
    """Return the first evidence gate outcome."""
    if not 20 <= tumor[0] <= 39 or tumor[2] != 2 or normal[0] < 20 or normal[2] != 0:
        return "profile"
    if (all_discordant is not True or raw_alt_templates <= 0
            or raw_alt_templates != reciprocal_discordant_templates):
        return "incomplete_pairs"
    if older_index:
        return "older_dna_index"
    if rna_alt > 0:
        return "rna_conflict"
    return "eligible"


def pinned_json(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"checksum mismatch for {path}")
    return json.loads(data)


def exact_rows(rows):
    index = {}
    for row in rows:
        key = row["sample_id"], tuple(row["key"])
        if key in index:
            raise ValueError("duplicate sample/allele identity")
        index[key] = row
    return index


def build_rows(native, evidence, existing):
    native_rows = exact_rows(native)
    evidence_rows = exact_rows(evidence)
    old_rows = exact_rows(existing)
    if native_rows.keys() != evidence_rows.keys():
        raise ValueError("native and evidence allele sets differ")
    if native_rows.keys() & old_rows.keys():
        raise ValueError("weak source intersects the existing test packet")
    result = []
    for key, row in native_rows.items():
        source = evidence_rows[key]
        for field in ("older_dna_index", "raw_ALT_templates", "paired_REF_ALT_templates"):
            if row[field] != source[field]:
                raise ValueError(f"archived source evidence differs for {key}")
        rna = row["original_RNA_observations"]
        if (rna != source["support"]["tumor_rna"] or row["training_target"] is not None
                or source["training_target"] is not None or row["native_stage"] != "scored"):
            raise ValueError(f"unreconciled native row {key}")
        rna_alt = rna["allele_counts"].get("ALT", 0)
        reason = weak_reference_reason(
            row["native_precap_tumor"], row["native_precap_normal"],
            all_discordant=source["all_focal_ALT_confined_to_discordant_mates"],
            raw_alt_templates=source["raw_ALT_templates"],
            reciprocal_discordant_templates=source["paired_REF_ALT_templates"],
            older_index=source["older_dna_index"], rna_alt=rna_alt,
        )
        result.append({
            **row, "rule_outcome": reason, "biological_target": None,
            "weak_target": None,
            "rna_observed": rna["read_depth"] > 0, "rna_alt": rna_alt,
        })
    return result


def packet_plan(source, current_test):
    inputs = {name: pinned_json(source / name, digest) for name, digest in PINS.items()}
    native = inputs["mixed-native-model-test-manifest.json"]
    full = inputs["mixed-full-report.json"]
    panel = inputs["mixed-full-diagnostic-panel.json"]
    novelty = inputs["novelty.json"]
    frame = inputs["mixed-full-frame.json"]
    leads = inputs["mixed-template/review-leads.json"]
    recent = pinned_json(current_test, EXISTING_TEST_SHA)
    if (native["source_panel_sha256"] != PINS["mixed-full-diagnostic-panel.json"]
            or panel["report_sha256"] != PINS["mixed-full-report.json"]
            or native["reference_sha256"] != panel["reference_sha256"]
            or native["reference_sha256"] != recent["reference_sha256"]
            or novelty["checkpoint_sha256"] != native["checkpoint_sha256"]
            or full["frame_sha256"] != PINS["mixed-full-frame.json"]
            or frame["source_sha256"] != PINS["mixed-template/review-leads.json"]
            or leads["novelty_sha256"] != PINS["novelty.json"]
            or novelty["physical_novel_candidate_matches"] != 0
            or novelty["labels_admitted"] != 0 or len(native["rows"]) != 67):
        raise ValueError("novelty, reference, or archive provenance mismatch")
    full_rows = exact_rows(full["rows"])
    if full_rows.keys() != exact_rows(frame["rows"]).keys() or full_rows.keys() != exact_rows(leads["rows"]).keys():
        raise ValueError("evidence rows do not trace to the frozen novelty frame")
    if any(row != full_rows.get(key) for key, row in exact_rows(panel["rows"]).items()):
        raise ValueError("diagnostic panel disagrees with full evidence")
    ledger = build_rows(native["rows"], panel["rows"], recent["rows"])
    return {
        "policy": POLICY, "checkpoint_sha256": native["checkpoint_sha256"],
        "reference": native["reference"], "reference_sha256": native["reference_sha256"],
        "training_target": None, "biological_target": None, "weak_target_role": "DNA-only engineering control",
        "inputs_sha256": {**PINS, "existing_test_manifest": EXISTING_TEST_SHA},
        "existing_test_donors": sorted({row["donor_id"] for row in recent["rows"]}),
        "ledger": ledger,
    }, native, full


def finalize_measurements(dataset, exact_counts):
    """Release weak targets only after exact reciprocal REF/ALT verification."""
    admitted = []
    for row in dataset["ledger"]:
        if row["rule_outcome"] != "eligible":
            continue
        usable = exact_counts[(row["sample_id"], tuple(row["key"]))]
        row["exact_fragment_counts"] = usable
        template_count = row["raw_ALT_templates"]
        if usable is None or tuple(usable[1:]) != (2, template_count, 0, template_count):
            row["rule_outcome"] = "reciprocal_reference_mates_unverified"
            continue
        row["weak_target"] = 0
        admitted.append(row)
    donors = Counter(row["donor_id"] for row in admitted)
    if len(donors) < 2:
        raise ValueError("weak label pilot needs at least two verified donor groups")
    fit_donor = min(donors, key=lambda donor: (-donors[donor], donor))
    for row in admitted:
        row["split"] = "fit" if row["donor_id"] == fit_donor else "held"
    dataset["admission_counts"] = dict(Counter(row["rule_outcome"] for row in dataset["ledger"]))
    dataset["rows"] = admitted


def atomic_json(path, data):
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(data, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)
