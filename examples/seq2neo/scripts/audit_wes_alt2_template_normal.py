#!/usr/bin/env python3
"""Audit fixed template and covered-normal concordance at exact ALT2 alleles.

This CLI is a fixed-rule, exploratory diagnostic. It consumes one bound JSON
ledger that already carries the archived LL DNA, LL DNA+RNA and IL DNA frames
for exact GRCh38 SNVs together with the read-level evidence measured by the
paired-template recount policy of ``review_wes_alt2_templates.py``. The audit
never fits thresholds, never relabels truth, never reruns DeepSomatic and never
authorizes training.

The ledger is a JSON object with the reference build and a panels array that
contains exactly the panels ``LL/dna``, ``LL/dna_rna`` and ``IL/dna``. Every
panel carries a nonempty row list. Every row carries the exact allele key
``[contig, 1-based POS, REF, ALT]``, the strict booleans ``highconf``,
``other_truth``, ``corrected_alt2`` and ``baseline_pass``, and the tumor and
normal evidence objects.

Evidence objects are null outside the audited scope (baseline PASS corrected
ALT2) and inside the scope a null means unavailable while an integer zero is a
measured zero. Tumor evidence carries the integer counts ``alt_templates``,
``dual_mate_alt_templates`` and ``discordant_alt_mate_templates`` with
``0 <= discordant <= dual <= alt``. Normal evidence carries the integer counts
``usable_templates``, ``alt_templates`` and ``conflicting_templates`` with
``0 <= conflicting <= alt <= usable``.

The fixed rules are:

* normal signal -- the normal is covered at the existing v3.5 normal depth
  convention (at least 20 usable templates applied to template counts) and
  shows at least one ALT-bearing template without contrary observations;
* tumor signal -- at least one discordant ALT-bearing mate pair, which is
  unresolved when no ALT-bearing template has both mate ordinals observed;
* primary arm -- both signals positive;
* normal-only and tumor-only arms -- the respective signal used alone as
  predeclared component controls.

No threshold is chosen from the LL or IL outcomes. The report preserves every
row and every evidence object, reports the signal state of every row, lists the
exact keys each arm removes, and records the grouped counts and the gate
reasons of every panel. Rows whose required signal is unresolved are kept.
"""

import argparse
import hashlib
import json
import os
import platform
import tempfile
from pathlib import Path

SCHEMA = "wes_alt2_template_normal_audit.v1"
REFERENCE = "GRCh38"
PANELS = ("LL/dna", "LL/dna_rna", "IL/dna")
ARMS = ("primary", "normal_only", "tumor_only")
GROUPS = (
    "highconf",
    "corrected_alt2_highconf",
    "corrected_alt2_fp_proxy",
    "all_fp_proxy",
)
PROTECTED_GROUP = "corrected_alt2_highconf"
FP_GROUP = "corrected_alt2_fp_proxy"
MIN_NORMAL_TEMPLATES = 20
TUMOR_FIELDS = (
    "alt_templates",
    "dual_mate_alt_templates",
    "discordant_alt_mate_templates",
)
NORMAL_FIELDS = ("usable_templates", "alt_templates", "conflicting_templates")
ROW_FLAGS = ("highconf", "other_truth", "corrected_alt2", "baseline_pass")
BASES = ("A", "C", "G", "T")
POSITIVE = "positive"
NEGATIVE = "negative"
UNRESOLVED = "unresolved"
UNAVAILABLE = "unavailable"
OUT_OF_SCOPE = "out_of_scope"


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


def parse_bool(value, field):
    """Validate one strict boolean field."""
    if type(value) is not bool:
        raise ValueError(f"expected a strict boolean {field}, found {value!r}")
    return value


def parse_count(value, field):
    """Validate one nonnegative integer count."""
    if type(value) is not int or value < 0:
        raise ValueError(f"expected a nonnegative integer {field}, found {value!r}")
    return value


def parse_evidence(raw, fields, label):
    """Validate one evidence object and return its canonical form."""
    if raw is None:
        return None
    if not isinstance(raw, dict):
        raise ValueError(f"expected a {label} evidence object or null")
    missing = [field for field in fields if field not in raw]
    if missing:
        raise ValueError(f"missing {label} evidence fields: {missing}")
    evidence = {
        field: parse_count(raw[field], f"{label}.{field}") for field in fields
    }
    return evidence


def parse_tumor(raw):
    """Validate one tumor evidence object."""
    evidence = parse_evidence(raw, TUMOR_FIELDS, "tumor")
    if evidence is None:
        return None
    alt, dual, discordant = (
        evidence["alt_templates"],
        evidence["dual_mate_alt_templates"],
        evidence["discordant_alt_mate_templates"],
    )
    if not 0 <= discordant <= dual <= alt:
        raise ValueError(
            "tumor evidence requires 0 <= discordant <= dual <= alt, found "
            f"{discordant}, {dual}, {alt}"
        )
    return evidence


def parse_normal(raw):
    """Validate one normal evidence object."""
    evidence = parse_evidence(raw, NORMAL_FIELDS, "normal")
    if evidence is None:
        return None
    usable, alt, conflicting = (
        evidence["usable_templates"],
        evidence["alt_templates"],
        evidence["conflicting_templates"],
    )
    if not 0 <= conflicting <= alt <= usable:
        raise ValueError(
            "normal evidence requires 0 <= conflicting <= alt <= usable, found "
            f"{conflicting}, {alt}, {usable}"
        )
    return evidence


def parse_row(raw):
    """Validate one ledger row and return its canonical form."""
    if not isinstance(raw, dict):
        raise ValueError("expected ledger row objects")
    for field in ("key", *ROW_FLAGS, "tumor", "normal"):
        if field not in raw:
            raise ValueError(f"missing required row field {field}")
    key = parse_key(raw["key"])
    flags = {field: parse_bool(raw[field], field) for field in ROW_FLAGS}
    if flags["highconf"] and flags["other_truth"]:
        raise ValueError(f"conflicting truth flags at {list(key)}")
    tumor = parse_tumor(raw["tumor"])
    normal = parse_normal(raw["normal"])
    in_scope = flags["baseline_pass"] and flags["corrected_alt2"]
    if not in_scope and (tumor is not None or normal is not None):
        raise ValueError(
            f"evidence must be null outside baseline PASS corrected ALT2 at "
            f"{list(key)}"
        )
    return {
        "key": key,
        **flags,
        "tumor": tumor,
        "normal": normal,
        "in_scope": in_scope,
    }


def parse_panel(raw):
    """Validate one panel object and return its canonical form."""
    if not isinstance(raw, dict):
        raise ValueError("expected panel objects")
    name = raw.get("panel")
    if name not in PANELS:
        raise ValueError(f"expected a panel in {list(PANELS)}, found {name!r}")
    rows = raw.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError(f"{name}: expected a nonempty row list")
    donor = raw.get("donor", name.split("/")[0])
    if not isinstance(donor, str) or not donor:
        raise ValueError(f"{name}: expected a nonempty donor identity")
    tumor_source = raw.get("tumor_source", name)
    normal_source = raw.get("normal_source", donor)
    for label, value in (("tumor_source", tumor_source),
                         ("normal_source", normal_source)):
        if not isinstance(value, str) or not value:
            raise ValueError(f"{name}: expected a nonempty {label}")
    parsed, keys = [], set()
    for raw_row in rows:
        row = parse_row(raw_row)
        if row["key"] in keys:
            raise ValueError(f"{name}: duplicate canonical key {list(row['key'])}")
        keys.add(row["key"])
        parsed.append(row)
    return {
        "panel": name,
        "donor": donor,
        "tumor_source": tumor_source,
        "normal_source": normal_source,
        "rows": parsed,
    }


def parse_ledger(payload):
    """Parse the bound ledger into validated panels."""
    ledger = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(ledger, dict):
        raise ValueError("expected a ledger object")
    if ledger.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")
    raw_panels = ledger.get("panels")
    if not isinstance(raw_panels, list) or not raw_panels:
        raise ValueError("expected a nonempty panels list")
    panels, names = [], set()
    for raw_panel in raw_panels:
        panel = parse_panel(raw_panel)
        if panel["panel"] in names:
            raise ValueError(f"duplicate panel {panel['panel']!r}")
        names.add(panel["panel"])
        panels.append(panel)
    if names != set(PANELS):
        raise ValueError(
            f"expected exactly the panels {list(PANELS)}, found {sorted(names)}"
        )
    return panels


def check_agreement(panels):
    """Require shared donor truth and shared evidence to agree."""
    by_donor = {}
    for panel in panels:
        by_donor.setdefault(panel["donor"], []).append(panel)
    for donor, group in sorted(by_donor.items()):
        if len(group) < 2:
            continue
        first = group[0]
        keys = {row["key"] for row in first["rows"]}
        for panel in group[1:]:
            other = {row["key"] for row in panel["rows"]}
            if keys != other:
                raise ValueError(
                    f"{donor}: panels {first['panel']} and {panel['panel']} do "
                    "not agree on the exact allele keys"
                )
            for panel_row, other_row in zip(
                sorted(first["rows"], key=lambda row: row["key"]),
                sorted(panel["rows"], key=lambda row: row["key"]),
            ):
                for field in ("highconf", "other_truth", "corrected_alt2"):
                    if panel_row[field] != other_row[field]:
                        raise ValueError(
                            f"{donor}: panels {first['panel']} and "
                            f"{panel['panel']} disagree on {field} at "
                            f"{list(panel_row['key'])}"
                        )
    for field, source in (("normal", "normal_source"), ("tumor", "tumor_source")):
        by_source = {}
        for panel in panels:
            by_source.setdefault(panel[source], []).append(panel)
        for name, group in sorted(by_source.items()):
            if len(group) < 2:
                continue
            for index, panel in enumerate(group):
                for other in group[index + 1:]:
                    other_rows = {row["key"]: row for row in other["rows"]}
                    for row in panel["rows"]:
                        peer = other_rows.get(row["key"])
                        if peer is None or not row["in_scope"]:
                            continue
                        if row[field] is None or peer[field] is None:
                            continue
                        if row[field] != peer[field]:
                            raise ValueError(
                                f"{name}: shared {field} evidence disagrees at "
                                f"{list(row['key'])} between {panel['panel']} and "
                                f"{other['panel']}"
                            )


def row_groups(row):
    """Return the recorded groups of one row, excluding other recorded truth."""
    if row["other_truth"]:
        return []
    groups = []
    if row["highconf"]:
        groups.append("highconf")
        if row["corrected_alt2"]:
            groups.append("corrected_alt2_highconf")
    else:
        if row["corrected_alt2"]:
            groups.append("corrected_alt2_fp_proxy")
        groups.append("all_fp_proxy")
    return groups


def tumor_state(tumor):
    """Return the tumor signal state of one row."""
    if tumor is None:
        return UNAVAILABLE
    if tumor["dual_mate_alt_templates"] == 0:
        return UNRESOLVED
    if tumor["discordant_alt_mate_templates"] >= 1:
        return POSITIVE
    return NEGATIVE


def normal_state(normal):
    """Return the normal signal state of one row."""
    if normal is None:
        return UNAVAILABLE
    if normal["usable_templates"] < MIN_NORMAL_TEMPLATES:
        return UNRESOLVED
    if normal["alt_templates"] >= 1 and normal["conflicting_templates"] == 0:
        return POSITIVE
    return NEGATIVE


def arm_state(arm, normal, tumor):
    """Return the signal state of one row under one arm."""
    if arm == "normal_only":
        return normal
    if arm == "tumor_only":
        return tumor
    if normal == OUT_OF_SCOPE or tumor == OUT_OF_SCOPE:
        return OUT_OF_SCOPE
    if normal == UNAVAILABLE or tumor == UNAVAILABLE:
        return UNAVAILABLE
    if normal == UNRESOLVED or tumor == UNRESOLVED:
        return UNRESOLVED
    if normal == POSITIVE and tumor == POSITIVE:
        return POSITIVE
    return NEGATIVE


def count_states(states):
    """Return the deterministic state counts of one state collection."""
    counts = {
        state: 0
        for state in (POSITIVE, NEGATIVE, UNRESOLVED, UNAVAILABLE, OUT_OF_SCOPE)
    }
    for state in states:
        counts[state] += 1
    return counts


def gate_for(arm, panel_rows, removed):
    """Return the gate status and reasons of one panel under one arm."""
    protected = [
        row for row in panel_rows
        if row["in_scope"] and PROTECTED_GROUP in row_groups(row)
    ]
    proxies = [
        row for row in panel_rows
        if row["in_scope"] and FP_GROUP in row_groups(row)
    ]
    removed_keys = {row["key"] for row in removed}
    removed_proxies = [row for row in proxies if row["key"] in removed_keys]
    losses = [row for row in protected if row["key"] in removed_keys]
    reasons = []
    status = "favorable"
    if not protected:
        reasons.append("no_baseline_corrected_alt2_highconf")
        status = "inconclusive"
    if not proxies:
        reasons.append("no_baseline_corrected_alt2_fp_proxy")
        status = "inconclusive"
    if proxies and not removed_proxies:
        reasons.append("no_fp_proxy_removed")
        status = "unfavorable"
    if losses:
        reasons.append("protected_highconf_loss")
        status = "unfavorable"
    if not reasons:
        reasons.append("fp_proxy_reduction_without_protected_loss")
    return {
        "status": status,
        "reasons": reasons,
        "baseline_corrected_alt2_highconf": len(protected),
        "baseline_corrected_alt2_fp_proxy": len(proxies),
        "removed_corrected_alt2_fp_proxy": len(removed_proxies),
        "remaining_corrected_alt2_fp_proxy": len(proxies) - len(removed_proxies),
        "protected_highconf_losses": len(losses),
    }


def build_panels(panels):
    """Return the report body of every panel."""
    body = {}
    for panel in panels:
        rows = panel["rows"]
        panel_body = {
            "panel": panel["panel"],
            "donor": panel["donor"],
            "tumor_source": panel["tumor_source"],
            "normal_source": panel["normal_source"],
            "rows": [],
            "groups": {
                group: {"rows": 0, "states": {arm: {} for arm in ARMS}}
                for group in GROUPS
            },
            "arms": {},
        }
        signals = {}
        for row in rows:
            if row["in_scope"]:
                normal = normal_state(row["normal"])
                tumor = tumor_state(row["tumor"])
            else:
                # Rows outside baseline PASS corrected ALT2 carry no evidence
                # and are never subject to a rule.
                normal = tumor = OUT_OF_SCOPE
            states = {arm: arm_state(arm, normal, tumor) for arm in ARMS}
            groups = row_groups(row)
            signals[row["key"]] = states
            panel_body["rows"].append(
                {
                    "key": list(row["key"]),
                    **{
                        field: row[field]
                        for field in (*ROW_FLAGS, "in_scope")
                    },
                    "groups": groups,
                    "tumor": row["tumor"],
                    "normal": row["normal"],
                    "signals": {
                        "tumor": tumor,
                        "normal": normal,
                        **{arm: states[arm] for arm in ARMS},
                    },
                }
            )
            for group in groups:
                panel_body["groups"][group]["rows"] += 1
                for arm in ARMS:
                    counts = panel_body["groups"][group]["states"][arm]
                    counts[states[arm]] = counts.get(states[arm], 0) + 1
        for arm in ARMS:
            removed = [
                row for row in rows
                if row["in_scope"] and signals[row["key"]][arm] == POSITIVE
            ]
            removed_keys = sorted(row["key"] for row in removed)
            removed_groups = {}
            for row in removed:
                for group in row_groups(row):
                    removed_groups[group] = removed_groups.get(group, 0) + 1
            panel_body["arms"][arm] = {
                "removed": len(removed),
                "removed_keys": [list(key) for key in removed_keys],
                "removed_by_group": {
                    group: removed_groups.get(group, 0) for group in GROUPS
                },
                "state_counts": count_states(
                    signals[row["key"]][arm] for row in rows
                ),
                "gate": gate_for(arm, rows, removed),
            }
        body[panel["panel"]] = panel_body
    return body


def overall_gate(panel_bodies, arm):
    """Return the all-panel gate of one arm."""
    gates = [body["arms"][arm]["gate"] for body in panel_bodies.values()]
    reasons = []
    for body in panel_bodies.values():
        for reason in body["arms"][arm]["gate"]["reasons"]:
            if reason not in reasons:
                reasons.append(reason)
    status = "favorable"
    if any(gate["status"] == "unfavorable" for gate in gates):
        status = "unfavorable"
    elif any(gate["status"] == "inconclusive" for gate in gates):
        status = "inconclusive"
    return {
        "status": status,
        "reasons": reasons,
        "panels": {
            name: body["arms"][arm]["gate"]["status"]
            for name, body in sorted(panel_bodies.items())
        },
    }


def build(args):
    """Bind the ledger and build the fixed-rule report."""
    payload, binding = read_bound(args.ledger, args.ledger_sha256)
    panels = parse_ledger(payload)
    check_agreement(panels)
    panel_bodies = build_panels(panels)
    implementation = digest(Path(__file__).read_bytes())
    review = Path(__file__).with_name("review_wes_alt2_templates.py")
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": {
            "study": "fixed template and covered-normal concordance at exact "
                     "baseline PASS corrected ALT2 alleles",
            "training_authorized": False,
            "label_mutated": False,
            "exploratory_only": True,
            "independent_truth_claimed": False,
            "benchmark_reuse": True,
            "single_donor_evidence": True,
        },
        "inputs": {"ledger": binding},
        "implementation": {
            "script_sha256": implementation,
            "template_review_script_sha256": digest(review.read_bytes()),
        },
        "runtime": {"python": platform.python_version()},
        "policy": {
            "panels": list(PANELS),
            "arms": list(ARMS),
            "groups": list(GROUPS),
            "min_normal_usable_templates": MIN_NORMAL_TEMPLATES,
            "row_flags": list(ROW_FLAGS),
            "tumor_evidence_fields": list(TUMOR_FIELDS),
            "normal_evidence_fields": list(NORMAL_FIELDS),
            "normal_signal": "normal usable templates at or above the depth "
                             "floor with at least one ALT-bearing template and "
                             "no conflicting template",
            "tumor_signal": "at least one discordant ALT-bearing mate pair, "
                            "unresolved when no ALT-bearing template has both "
                            "mate ordinals observed",
            "primary_arm": "both signals positive",
            "control_arms": ["normal_only", "tumor_only"],
            "scope": "baseline PASS corrected ALT2 rows only",
            "unresolved_rows": "retained in the report",
            "null_evidence": "unavailable inside the scope; an integer zero is "
                             "a measured zero",
            "out_of_scope_evidence": "must be null",
            "template_unit": "alignment-level template grouped by read group "
                             "and query name; molecule identity and duplex "
                             "confirmation unobserved",
            "mate_overlap_opportunity": "explicit; both mate ordinals observed "
                                        "at the site",
        },
        "panels": panel_bodies,
        "overall": {arm: overall_gate(panel_bodies, arm) for arm in ARMS},
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("template normal audit output directory must be fresh")
    report = build(args)
    with tempfile.TemporaryDirectory(prefix=".template-normal-audit-",
                                     dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        (stage / "report.json").write_text(
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("template normal audit output directory must be fresh")
        os.rename(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        parser.exit(2, f"template normal audit failed: {error}\n")


if __name__ == "__main__":
    main()
