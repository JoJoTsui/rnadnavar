#!/usr/bin/env python3
"""Freeze and adjudicate the WES ALT2 pilot evidence review."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import platform
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

from replay_wes_alt2_inventory import (
    CANDIDATES,
    KEY,
    TRAIN,
    VIEWS,
    allele_key,
    bind,
    candidate_alt_counts,
    sha256,
    tsv_reader,
)

POPULATIONS = ("negative_selected", "negative_near_miss", "positive_selected", "positive_near_miss")
BINDINGS = ("identities", "anchors", "known_positives", "positive_nominations")
SOURCE_KINDS = ("alignment_artifact", "independent_tumor", "independent_somatic")
SELECTED_FILES = {"admitted_weak_negative": "weak_negatives.tsv.gz",
                  "independently_supported_positive": "independent_positives.tsv.gz"}
AUDIT_FILE = "evidence_audit.tsv.gz"
FIELDS = (
    *KEY, "project_id", "assay", "depth_band", "tumor_depth", "tumor_alt", "suspected_vaf",
    "screen_eligibility", "candidate_membership", "alt_agreement", "population",
    "sampled", "inclusion_probability", "disposition", "reason", "label", "provenance",
    "source_id", "reviewer", "review_outcome", "observations",
)


def read_json(path, schema):
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["schema"] != schema:
        raise ValueError(f"{path}: expected schema {schema}")
    return data


def write_json(path, value):
    path.write_text(json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def evidence_key(values):
    if (not isinstance(values, list) or len(values) != len(KEY) or type(values[2]) is not int
            or any(not isinstance(values[i], str) or not values[i] for i in (0, 1, 3, 4))):
        raise ValueError("expected a canonical evidence key with integer VCF POS")
    sample, chrom, pos, ref, alt = values
    return allele_key(dict(zip(KEY, (sample, chrom, str(pos), ref, alt))), KEY, sample, "evidence")


def indexed_rows(rows):
    index = {}
    for row in rows:
        key = evidence_key(row["key"])
        if key in index:
            raise ValueError("duplicate exact allele in an evidence input")
        index[key] = {name: value for name, value in row.items() if name != "key"}
    return index


def integer(value, minimum):
    return type(value) is int and value >= minimum


def required_zero_alt_depth(af, confidence):
    # Invert P(zero ALT reads) = (1 - AF)^depth, as in the paired label gate.
    return math.ceil(math.log1p(-confidence) / math.log1p(-af))


def bounded_input(policy_path, description, schema, reference=None):
    path = (policy_path.parent / description["path"]).resolve()
    bound = bind(path, description["sha256"])
    data = read_json(path, schema)
    if reference is not None and data["reference_fasta_sha256"] != reference:
        raise ValueError(f"{path}: evidence reference differs from inventory reference")
    return data, bound


def load_policy(path):
    policy = read_json(path, "wes_alt2_evidence_policy.v1")
    if policy["run_class"] not in ("pilot", "fixture") or not policy["review_procedure"].strip():
        raise ValueError("a pilot or fixture run class and a frozen review procedure are required")
    sampling = policy["sampling"]
    quotas = sampling["per_sample_depth"]
    if (not sampling["seed"] or set(quotas) != set(POPULATIONS)
            or not all(integer(value, 0) for value in quotas.values())):
        raise ValueError("freeze a seed and a nonnegative integer quota for every sampling population")
    rules = policy["rules"]
    confidence = rules["negative_confidence"]
    if (type(confidence) not in (int, float) or not 0 < confidence < 1
            or not integer(rules["min_positive_tumor_alt"], 1)
            or not integer(rules["min_positive_normal_depth"], 1)
            or not integer(rules["min_positive_rows"], 1)
            or not isinstance(rules["artifact_rules"], list)
            or any(not isinstance(rule, str) or not rule for rule in rules["artifact_rules"])):
        raise ValueError("invalid frozen admission rules")
    if set(policy["bindings"]) != set(BINDINGS):
        raise ValueError("declare all evidence bindings, with null for unavailable inputs")
    for source in policy["sources"].values():
        if source["kind"] not in SOURCE_KINDS:
            raise ValueError("unrecognized frozen evidence source kind")
    return policy


def load_review_inputs(path, policy, reference):
    bindings = {}
    bound = {}
    for name, desc in policy["bindings"].items():
        if desc is None:
            continue
        schema = {
            "identities": "wes_alt2_sample_identities.v1",
            "anchors": "wes_alt2_exact_alleles.v1",
            "known_positives": "wes_alt2_exact_alleles.v1",
            "positive_nominations": "wes_alt2_positive_nominations.v1",
        }[name]
        compatible_reference = None if name == "identities" else reference
        bindings[name], bound[name] = bounded_input(path, desc, schema, compatible_reference)

    sources = defaultdict(dict)
    bound_sources = {}
    digests = set()
    for source_id, desc in policy["sources"].items():
        data, source_binding = bounded_input(path, desc, "wes_alt2_evidence_source.v1", reference)
        if (data["source_id"] != source_id or data["kind"] != desc["kind"] or not data["method"].strip()
                or source_binding["sha256"] in digests):
            raise ValueError("evidence source ID, method, kind, or content identity conflicts with policy")
        digests.add(source_binding["sha256"])
        bound_sources[source_id] = {**source_binding, "kind": data["kind"], "method": data["method"]}
        for key, observation in indexed_rows(data["rows"]).items():
            if "kind" in observation:
                raise ValueError("observation cannot redeclare its source-level kind")
            sources[key][source_id] = {"kind": data["kind"], **observation}
    return bindings, sources, {"bindings": bound, "sources": bound_sources}


def identity_index(document):
    ids = {}
    for row in document.get("samples", []):
        sample = row["sample_id"]
        if (sample in ids or row["project_id"] != sample.rpartition("_")[0]
                or row["split"] not in ("train", "development", "confirmation")
                or row["sample_scope"] not in ("pilot", "held_out", "additional", "external")
                or not all(isinstance(row[field], str) and row[field].strip()
                           for field in ("patient_id", "replicate_group", "assay"))):
            raise ValueError("ambiguous sample, project, split, assay, or replicate identity")
        ids[sample] = row
    held_out = [row for row in ids.values() if row["split"] != "train" or row["sample_scope"] == "held_out"]
    held_patients = {row["patient_id"] for row in held_out}
    held_replicates = {row["replicate_group"] for row in held_out}
    leaking = {sample for sample, row in ids.items()
               if row["patient_id"] in held_patients or row["replicate_group"] in held_replicates}
    return ids, leaking


def reserved_identity_coverage(receipt, identities):
    declaration = receipt["inputs"]["sample_pools"]["reserved"]
    path = Path(declaration["path"])
    bound = bind(path, declaration["sha256"])
    pool = json.loads(path.read_text(encoding="utf-8"))
    reserved = {row["sample_id"] for row in pool["samples"] if row["sample_pool"] == "reserved"}
    if pool["schema_version"] != 1 or len(reserved) != len(pool["samples"]):
        raise ValueError("invalid reserved sample pool bound to inventory")
    missing = sorted(reserved - identities.keys())
    misclassified = sorted(sample for sample in reserved & identities.keys()
                           if identities[sample]["sample_scope"] != "held_out"
                           or identities[sample]["split"] == "train")
    return {
        "input": bound, "expected_count": len(reserved), "complete": not (missing or misclassified),
        "missing": missing, "misclassified": misclassified,
    }


def base_reason(key, row, identities, leaking, receipt_samples, anchors, known_positives, kind):
    sample = key[0]
    identity = identities.get(sample)
    if key[1] not in TRAIN or sample in leaking:
        return "prohibited_split_or_replicate"
    if identity:
        if identity["sample_scope"] == "external":
            return "external_exploratory_only"
        if identity["sample_scope"] == "additional":
            return "additional_sample_requires_incremental_release"
        if identity["sample_scope"] != "pilot" or identity["split"] != "train" or identity["assay"] != "WES":
            return "prohibited_split_or_assay"
    if sample not in receipt_samples:
        return "sample_outside_released_inventory"
    if key in anchors:
        return "anchor_collision"
    if kind == "negative":
        if key in known_positives:
            return "known_positive_collision"
        if row["screen_eligibility"] != "primary":
            return "normal_uninformative_sensitivity"
    if row["candidate_membership"] != "exact_match":
        return f"candidate_{row['candidate_membership']}"
    if row["alt_agreement"] != "both_alt2":
        return "candidate_alt_discordance"
    return ""


def load_inventory(directory, receipt):
    rows = {}
    for view, name in VIEWS.items():
        path = directory / name
        declaration = receipt["outputs"][name]
        bind(path, declaration["sha256"])
        required = (*KEY, "project_id", "depth_band", "screen_eligibility", "admission", "candidate_membership",
                    "alt_agreement", "precap_td_depth", "precap_td_alt", "precap_td_vaf")
        row_count = 0
        with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
            for record in tsv_reader(stream, required, path):
                key = allele_key(record, KEY, record["sample_id"], path)
                if (key in rows or record["screen_eligibility"] != view or record["admission"] != "unassessed"
                        or record["project_id"] != key[0].rpartition("_")[0]):
                    raise ValueError("unexpected inventory view, prior admission, project, or duplicate exact key")
                depth = int(record["precap_td_depth"])
                alt = int(record["precap_td_alt"])
                vaf = float(record["precap_td_vaf"])
                if alt != 2 or depth < 2 or not 0 < vaf <= 1 or record["depth_band"] != depth_band(depth):
                    raise ValueError("invalid precap ALT2 inventory evidence")
                rows[key] = {
                    **{field: record[field] for field in ("project_id", "depth_band", "screen_eligibility",
                                                          "candidate_membership", "alt_agreement")},
                    "tumor_depth": depth, "tumor_alt": alt, "suspected_vaf": vaf, "kind": "negative",
                }
                row_count += 1
        if row_count != declaration["rows"]:
            raise ValueError(f"{path}: inventory receipt count mismatch")
    return rows


def depth_band(depth):
    return next((name for upper, name in ((16, "le16"), (19, "17_19"), (39, "20_39"))
                 if depth <= upper), "ge40")


def add_positive_nominations(rows, nominations, receipt_samples):
    sites = defaultdict(set)
    for key in nominations:
        if key[0] in receipt_samples and key[1] in TRAIN:
            sites[key[0]].add(key)

    alt_counts = {}
    matched_stream = set()
    for sample, keys in sites.items():
        stream = receipt_samples[sample][CANDIDATES]
        if stream is not None:
            path = Path(stream["path"])
            bind(path, stream["sha256"])
            alt_counts.update(candidate_alt_counts(path, sample, keys))
            matched_stream.add(sample)
    for key, item in nominations.items():
        if key in rows:
            rows[key]["nomination_conflict"] = True
            continue
        depth = item["precap_td_depth"]
        alt = item["precap_td_alt"]
        if not integer(depth, 1) or not integer(alt, 0) or alt > depth:
            raise ValueError("invalid precap evidence in positive nomination")
        candidate_alt = alt_counts.get(key)
        membership = ("exact_match" if candidate_alt is not None
                      else "known_miss" if key[0] in matched_stream else "unknown")
        agreement = ("both_alt2" if alt == candidate_alt == 2
                     else "unmeasured" if candidate_alt is None else "discordant")
        rows[key] = {
            "project_id": key[0].rpartition("_")[0], "depth_band": depth_band(depth),
            "screen_eligibility": "positive_nomination", "candidate_membership": membership,
            "alt_agreement": agreement, "tumor_depth": depth, "tumor_alt": alt,
            "suspected_vaf": alt / depth, "kind": "positive",
        }


def make_plan(rows, sampling, policy_sha, inventory_sha):
    groups = defaultdict(list)
    for key, row in rows.items():
        group = (key[0], row["depth_band"], row["population"])
        groups[group].append(key)
    strata = []
    for (sample, band, population), keys in sorted(groups.items()):
        sample_count = min(len(keys), sampling["per_sample_depth"][population])
        rank = [
            (hashlib.sha256(json.dumps([sampling["seed"], population, *key]).encode()).hexdigest(), key)
            for key in keys
        ]
        selected = {key for _, key in sorted(rank)[:sample_count]}
        probability = sample_count / len(keys)
        for key in keys:
            rows[key].update(sampled=key in selected, inclusion_probability=f"{probability:.17g}")
        strata.append({
            "sample_id": sample, "depth_band": band, "population": population,
            "population_rows": len(keys), "sampled_rows": sample_count, "selected_keys": sorted(selected),
        })
    return {
        "schema": "wes_alt2_review_plan.v1", "policy_sha256": policy_sha, "inventory_receipt_sha256": inventory_sha,
        "strata": strata,
    }


def load_reviews(plan_path, review_path, plan, rows, sources):
    if plan_path.read_bytes() != plan.read_bytes():
        raise ValueError("supplied review plan differs from the frozen replay")
    data = read_json(review_path, "wes_alt2_evidence_review.v1")
    if data["plan_sha256"] != sha256(plan_path):
        raise ValueError("review is not bound to the exact plan")
    indexed = indexed_rows(data["entries"])
    for key, entry in indexed.items():
        if key not in rows or not rows[key]["sampled"] or not entry["reviewer"].strip():
            raise ValueError("review contains an unplanned allele or missing reviewer")
        if (not isinstance(entry["source_ids"], list)
                or len(set(entry["source_ids"])) != len(entry["source_ids"])
                or set(entry["source_ids"]) != set(sources.get(key, {}))):
            raise ValueError("review must cover every bound observation on the exact allele")
    return indexed


def read_counts(observation, name):
    depth = observation.get(f"{name}_depth")
    alt = observation.get(f"{name}_alt")
    if integer(depth, 1) and integer(alt, 0) and alt <= depth:
        return depth, alt
    return None


def adjudicate(row, observations, rules):
    supports = set()
    unresolved = set()
    for obs in observations.values():
        status = obs.get("status")
        if status == "conflict":
            return "conflicting_evidence"
        if status != "assessed":
            unresolved.add("ambiguous_or_unavailable_evidence")
            continue
        kind = obs["kind"]
        tumor = read_counts(obs, "tumor")
        if kind == "alignment_artifact":
            replicates = obs.get("replicates")
            if (obs.get("rule_id") in rules["artifact_rules"] and isinstance(replicates, list)
                    and all(isinstance(value, str) and value.strip() for value in replicates)
                    and len(set(replicates)) >= 2 and isinstance(obs.get("observation"), str)
                    and obs["observation"].strip()):
                supports.add("negative")
            else:
                unresolved.add("unreproduced_alignment_artifact")
        elif kind == "independent_tumor":
            af = row["suspected_vaf"]
            if tumor is None or not 0 < af < 1:
                unresolved.add("ambiguous_or_unavailable_evidence")
            else:
                required = required_zero_alt_depth(af, rules["negative_confidence"])
                obs["required_tumor_depth"] = required
                obs["zero_alt_detection_limit_af"] = -math.expm1(
                    math.log1p(-rules["negative_confidence"]) / tumor[0]
                )
                if tumor[1]:
                    unresolved.add("independent_tumor_alt_observed")
                elif tumor[0] >= required:
                    supports.add("negative")
                else:
                    unresolved.add("insufficient_tumor_detection_limit")
        else:
            if obs.get("classification") == "Germline":
                return "conflicting_evidence"
            if row["kind"] == "negative" and obs.get("classification") == "Somatic" and tumor and tumor[1] > 0:
                return "conflicting_evidence"
            normal = read_counts(obs, "normal")
            if (obs.get("classification") == "Somatic" and tumor and normal
                    and tumor[1] >= rules["min_positive_tumor_alt"]
                    and normal[0] >= rules["min_positive_normal_depth"] and normal[1] == 0):
                supports.add("positive")
            else:
                unresolved.add("insufficient_independent_somatic_evidence")
    if len(supports) > 1 or supports == {"negative"} and "independent_tumor_alt_observed" in unresolved:
        return "conflicting_evidence"
    if supports == {row["kind"]}:
        return ""
    if supports:
        return "conflicting_evidence"
    return min(unresolved, default="affirmative_evidence_unavailable")


def resolve(rows, reviews, sources, rules, bindings_complete):
    for key, row in rows.items():
        evidence = {name: dict(obs) for name, obs in sources.get(key, {}).items()}
        entry = reviews.get(key)
        row.update(observations=evidence, reviewer=entry["reviewer"] if entry else "",
                   source_id=";".join(sorted(evidence)))
        if not row["sampled"]:
            evidence_reason = "not_sampled"
        elif not entry:
            evidence_reason = "awaiting_review"
        else:
            evidence_reason = adjudicate(row, evidence, rules)
        row["review_outcome"] = evidence_reason or f"affirmative_{row['kind']}_support"
        if not row["reason"]:
            row["reason"] = (
                "admission_bindings_unavailable" if entry and not bindings_complete else evidence_reason
            )
    negative_bands = {(row["assay"], row["depth_band"]) for row in rows.values()
                      if not row["reason"] and row["kind"] == "negative"}
    for row in rows.values():
        if not row["reason"] and row["kind"] == "positive" and (row["assay"], row["depth_band"]) not in negative_bands:
            row["reason"] = "no_admitted_negative_in_assay_depth_band"
        if row["reason"]:
            row.update(disposition="unresolved", label="", provenance="")
        elif row["kind"] == "negative":
            row.update(disposition="admitted_weak_negative", label="Reference",
                       provenance="workflow_derived_weak_reference")
        else:
            row.update(disposition="independently_supported_positive", label="Somatic",
                       provenance="independently_supported_somatic")


def publish_tables(stage, rows):
    by_group = defaultdict(Counter)
    counts = Counter()
    files = (AUDIT_FILE, *SELECTED_FILES.values())
    with ExitStack() as stack:
        writers = {}
        for name in files:
            raw = stack.enter_context((stage / name).open("wb"))
            compressed = gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0)
            stream = stack.enter_context(io.TextIOWrapper(compressed, encoding="utf-8", newline=""))
            writer = csv.DictWriter(stream, FIELDS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writers[name] = writer
        for key, row in rows.items():
            name = SELECTED_FILES.get(row["disposition"])
            output = {**row, **dict(zip(KEY, key)), "sampled": str(row["sampled"]).lower(),
                      "observations": json.dumps(row["observations"], sort_keys=True, allow_nan=False)}
            writers[AUDIT_FILE].writerow(output)
            counts[AUDIT_FILE] += 1
            if name:
                writers[name].writerow(output)
                counts[name] += 1
            group = (row["project_id"], key[0], row["depth_band"], row["population"],
                     row["disposition"], row["reason"], row["review_outcome"])
            by_group[group].update(rows=1, sampled=int(row["sampled"]))

    fields = ("project_id", "sample_id", "depth_band", "population", "disposition", "reason", "review_outcome")
    return counts, [{**dict(zip(fields, group)), **values} for group, values in sorted(by_group.items())]


def run(args):
    if (args.outdir.exists() or args.outdir.is_relative_to(args.inventory_dir)
            or (args.plan is None) != (args.review is None)):
        raise ValueError("provide a fresh output directory and either both review and plan or neither")
    policy = load_policy(args.policy)
    receipt_path = args.inventory_dir / "receipt.json"
    receipt_record = bind(receipt_path, policy["inventory_receipt_sha256"])
    receipt = read_json(receipt_path, "wes_alt2_inventory_receipt.v1")
    if receipt["reference"]["build"] != "GRCh38" or receipt["train_contigs"] != list(TRAIN):
        raise ValueError("inventory reference or split differs from the pilot contract")
    bindings, sources, input_bindings = load_review_inputs(args.policy, policy, receipt["reference"]["fasta_sha256"])
    release_samples = receipt["inputs"]["samples"]
    identities, leaking = identity_index(bindings.get("identities", {}))
    reserved_coverage = reserved_identity_coverage(receipt, identities)
    anchors = {evidence_key(key) for key in bindings.get("anchors", {}).get("keys", [])}
    known = {evidence_key(key) for key in bindings.get("known_positives", {}).get("keys", [])}
    rows = load_inventory(args.inventory_dir, receipt)
    add_positive_nominations(rows, indexed_rows(bindings.get("positive_nominations", {}).get("rows", [])),
                             release_samples)
    for key, row in rows.items():
        row["assay"] = identities.get(key[0], {}).get("assay", "")
        reason = base_reason(key, row, identities, leaking, release_samples, anchors, known, row["kind"])
        if not reason and row.get("nomination_conflict"):
            reason = "conflicting_nomination"
        if not reason and "identities" in bindings and key[0] not in identities:
            reason = "sample_identity_unavailable"
        row["reason"] = reason
        row["population"] = f"{row['kind']}_{'near_miss' if reason else 'selected'}"

    policy_sha = sha256(args.policy)
    with tempfile.TemporaryDirectory(dir=args.outdir.parent, prefix=f".{args.outdir.name}.") as staging:
        stage = Path(staging) / "audit"
        stage.mkdir()
        plan = stage / "review_plan.json"
        write_json(plan, make_plan(rows, policy["sampling"], policy_sha, receipt_record["sha256"]))
        reviews = load_reviews(args.plan, args.review, plan, rows, sources) if args.review else {}
        resolve(rows, reviews, sources, policy["rules"], set(bindings) == set(BINDINGS) and reserved_coverage["complete"])
        counts, groups = publish_tables(stage, rows)
        positives = counts["independent_positives.tsv.gz"]
        shortfall = max(policy["rules"]["min_positive_rows"] - positives, 0)
        summary = {
            "schema": "wes_alt2_evidence_summary.v1", "groups": groups,
            "reserved_identity_coverage": reserved_coverage,
            "positive_coverage": {"qualified": positives, "target": policy["rules"]["min_positive_rows"],
                                  "shortfall": shortfall, "additional_samples_measured": 0,
                                  "next_step": ("assess_one_additional_eligible_WES_sample_if_released"
                                                if shortfall else "none")},
        }
        write_json(stage / "summary.json", summary)
        outputs = {name: {"sha256": sha256(stage / name), "rows": counts[name]}
                   for name in (AUDIT_FILE, *SELECTED_FILES.values())}
        outputs.update({name: {"sha256": sha256(stage / name)} for name in ("review_plan.json", "summary.json")})
        write_json(stage / "receipt.json", {
            "schema": "wes_alt2_evidence_receipt.v1", "run_class": policy["run_class"],
            "state": "adjudicated" if args.review else "awaiting_review", "training_approved": False,
            "reference": receipt["reference"],
            "key": {"fields": KEY, "pos_basis": "VCF 1-based"},
            "environment": {"python": platform.python_version()},
            "policy": {"path": str(args.policy), "sha256": policy_sha},
            "inventory_receipt": receipt_record, **input_bindings,
            "reserved_identity_coverage": reserved_coverage,
            "review_sha256": sha256(args.review) if args.review else None,
            "implementation_sha256": sha256(Path(__file__)),
            "inventory_reader_sha256": sha256(Path(__file__).with_name("replay_wes_alt2_inventory.py")),
            "outputs": outputs,
        })
        os.rename(stage, args.outdir)
    print(json.dumps({"audit_rows": counts[AUDIT_FILE], "weak_negatives": counts["weak_negatives.tsv.gz"],
                      "independent_positives": positives}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("inventory-dir", "policy", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    for name in ("plan", "review"):
        parser.add_argument(f"--{name}", type=Path)
    args = parser.parse_args()
    if args.outdir.is_symlink():
        parser.error("output directory must be fresh")
    for name, value in vars(args).items():
        if value is not None:
            setattr(args, name, value.resolve())
    try:
        run(args)
    except (OSError, ValueError, TypeError, KeyError, AttributeError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
