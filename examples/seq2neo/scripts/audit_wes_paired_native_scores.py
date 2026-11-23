#!/usr/bin/env python3
"""Replay the paired native WES score diagnostic over a bound GRCh38 ledger.

The ledger binds the SEQC2 LL DNA, LL DNA+RNA and IL DNA panels. Each row
carries the EvoSomatic native stage (status and somatic margin), the
DeepSomatic native DNA evidence (status and exact occurrence probabilities)
and the final-stage class, together with the frozen truth and baseline flags.

One fixed, recall-first diagnostic suppresses an EvoSomatic baseline PASS only
when DeepSomatic has an unambiguous, unique winner of Reference or Germline
among the exact single-ALT raw occurrences. A tie or an inconsistent winner
across occurrences is ambiguous and never suppresses. A missing comparator
never becomes a nonsomatic prediction: the row abstains and keeps its
baseline call.

The report is descriptive technical evidence. No threshold search, no
training authorization, no label mutation and no independent truth claim.
"""

import argparse
import hashlib
import json
import math
import os
import platform
import tempfile
from pathlib import Path

SCHEMA = "wes_paired_native_scores.v1"
REFERENCE = "GRCh38"
PANELS = ("LL", "IL")
MODES = ("dna", "dna_rna")
EVO_STATUSES = ("missing", "nominated", "scored")
DS_STATUSES = ("unavailable", "no_start", "other_allele", "joint_only",
                "ambiguous", "scored")
CLASSES = ("Reference", "Germline", "Somatic")
NON_SOMATIC_CLASSES = ("Reference", "Germline")
BASES = ("A", "C", "G", "T")
ROW_FIELDS = ("key", "highconf", "other_truth", "corrected_alt2",
              "baseline_pass", "evo_status", "evo_somatic_margin", "ds_status",
              "ds_probabilities", "ds_final_pass")
BOOLEAN_FIELDS = ("highconf", "other_truth", "corrected_alt2", "baseline_pass",
                  "ds_final_pass")
GROUP_NAMES = ("highconf", "corrected_alt2_highconf",
               "corrected_alt2_fp_proxies", "all_fp_proxies")
TIE_TOLERANCE = 1e-9
SUM_TOLERANCE = 1e-4


def digest(payload):
    """Return the SHA-256 hex digest of one byte payload."""
    return hashlib.sha256(payload).hexdigest()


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
        raise ValueError(f"expected an invalid canonical SNV key, found {raw_key!r}")
    chrom, position, ref, alt = raw_key
    if (not isinstance(chrom, str) or not chrom.startswith("chr")
            or len(chrom) < 4 or type(position) is not int or position < 1
            or ref not in BASES or alt not in BASES or ref == alt):
        raise ValueError(f"expected an invalid canonical SNV key, found {raw_key!r}")
    return (chrom, position, ref, alt)


def parse_boolean(row, field):
    """Validate one boolean row field."""
    value = row[field]
    if not isinstance(value, bool):
        raise ValueError(f"expected a boolean {field}, found {value!r}")
    return value


def parse_margin(row):
    """Validate the EvoSomatic somatic margin against the EvoSomatic status."""
    status = row["evo_status"]
    margin = row["evo_somatic_margin"]
    if status == "scored":
        if isinstance(margin, bool) or not isinstance(margin, (int, float)):
            raise ValueError("expected a numeric evo_somatic_margin for a "
                             "scored row")
        if not math.isfinite(float(margin)):
            raise ValueError("expected a finite evo_somatic_margin for a "
                             "scored row")
        return float(margin)
    if margin is not None:
        raise ValueError("expected a null evo_somatic_margin unless scored")
    return None


def parse_probabilities(row):
    """Validate the DeepSomatic raw occurrence probabilities."""
    status = row["ds_status"]
    probabilities = row["ds_probabilities"]
    if status != "scored":
        if probabilities is not None:
            raise ValueError("expected null ds_probabilities unless scored")
        return None
    if not isinstance(probabilities, list) or not probabilities:
        raise ValueError("expected a nonempty ds_probabilities list for a "
                         "scored row")
    for triple in probabilities:
        if not isinstance(triple, list) or len(triple) != 3:
            raise ValueError("expected ds_probabilities triples of "
                             "[Reference,Germline,Somatic]")
        for value in triple:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError("expected numeric ds_probabilities")
            if not math.isfinite(float(value)) or not 0.0 <= float(value) <= 1.0:
                raise ValueError("expected ds_probabilities in [0,1]")
        if abs(sum(float(value) for value in triple) - 1.0) > SUM_TOLERANCE:
            raise ValueError("expected ds_probabilities triples summing to one")
    return [tuple(float(value) for value in triple) for triple in probabilities]


def parse_row(raw_row):
    """Validate one ledger row and return its canonical form."""
    if not isinstance(raw_row, dict):
        raise ValueError("expected ledger row objects")
    missing = [field for field in ROW_FIELDS if field not in raw_row]
    if missing:
        raise ValueError(f"missing row fields: {', '.join(missing)}")
    row = {"key": parse_key(raw_row["key"])}
    for field in BOOLEAN_FIELDS:
        row[field] = parse_boolean(raw_row, field)
    evo_status = raw_row["evo_status"]
    if evo_status not in EVO_STATUSES:
        raise ValueError(f"expected an evo_status in {list(EVO_STATUSES)}, "
                         f"found {evo_status!r}")
    ds_status = raw_row["ds_status"]
    if ds_status not in DS_STATUSES:
        raise ValueError(f"expected a ds_status in {list(DS_STATUSES)}, "
                         f"found {ds_status!r}")
    row["evo_status"] = evo_status
    row["ds_status"] = ds_status
    row["evo_somatic_margin"] = parse_margin(raw_row)
    row["ds_probabilities"] = parse_probabilities(raw_row)
    if row["other_truth"] and (row["highconf"] or row["corrected_alt2"]):
        raise ValueError("conflicting truth flags for row "
                         f"{list(row['key'])}")
    return row


def parse_ledger(payload):
    """Parse the bound ledger into validated panel entries."""
    ledger = json.loads(payload.decode("utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(ledger, dict):
        raise ValueError("expected a ledger object")
    if ledger.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} ledger")
    raw_panels = ledger.get("panels")
    if not isinstance(raw_panels, list):
        raise ValueError("expected a ledger panel list")
    seen_modes = set()
    for entry in raw_panels:
        if not isinstance(entry, dict):
            raise ValueError("expected ledger panel objects")
        panel = entry.get("panel")
        mode = entry.get("mode")
        if panel not in PANELS:
            raise ValueError(f"expected a panel in {list(PANELS)}, found {panel!r}")
        if mode not in MODES:
            raise ValueError(f"expected a mode in {list(MODES)}, found {mode!r}")
        if (panel, mode) in seen_modes:
            raise ValueError(f"duplicate panel/mode entry {panel}/{mode}")
        seen_modes.add((panel, mode))
    if len(raw_panels) != 3:
        raise ValueError(f"expected exactly three panel entries, "
                         f"found {len(raw_panels)}")
    panels = []
    for entry in raw_panels:
        panel, mode = entry["panel"], entry["mode"]
        raw_available = entry.get("raw_available")
        if not isinstance(raw_available, bool):
            raise ValueError(f"expected a boolean raw_available for {panel}/{mode}")
        raw_rows = entry.get("rows")
        if not isinstance(raw_rows, list) or not raw_rows:
            raise ValueError(f"expected a nonempty row list for {panel}/{mode}")
        rows, keys = [], set()
        for raw_row in raw_rows:
            row = parse_row(raw_row)
            if row["key"] in keys:
                raise ValueError(f"duplicate exact allele key {list(row['key'])} "
                                 f"in {panel}/{mode}")
            keys.add(row["key"])
            rows.append(row)
        for row in rows:
            if not raw_available and row["ds_status"] == "scored":
                raise ValueError(f"contradictory raw availability for {panel}/{mode}")
            if raw_available and row["ds_status"] == "unavailable":
                raise ValueError(f"contradictory raw availability for {panel}/{mode}")
        panels.append({"panel": panel, "mode": mode,
                       "raw_available": raw_available, "rows": rows})
    check_dual_ll(panels)
    return panels


def check_dual_ll(panels):
    """Require the two LL panels to agree on keys and truth flags."""
    by_mode = {(entry["panel"], entry["mode"]): entry for entry in panels}
    dna = by_mode.get(("LL", "dna"))
    rna = by_mode.get(("LL", "dna_rna"))
    if dna is None or rna is None:
        raise ValueError("expected LL dna and dna_rna panels")
    left = {row["key"]: row for row in dna["rows"]}
    right = {row["key"]: row for row in rna["rows"]}
    if set(left) != set(right):
        raise ValueError("LL dna and dna_rna panels must agree on keys")
    for key, row in left.items():
        other = right[key]
        for field in ("corrected_alt2", "highconf", "other_truth"):
            if row[field] != other[field]:
                raise ValueError(f"LL dna and dna_rna panels must agree on "
                                 f"{field} at {list(key)}")


def resolve_ds(row):
    """Resolve the DeepSomatic raw winner of one row."""
    status = row["ds_status"]
    if status == "scored":
        winners = set()
        for triple in row["ds_probabilities"]:
            best = max(range(3), key=lambda index: triple[index])
            tied = [index for index in range(3)
                    if abs(triple[index] - triple[best]) <= TIE_TOLERANCE]
            if len(tied) > 1:
                return "ambiguous", None
            winners.add(CLASSES[best])
        if len(winners) != 1:
            return "ambiguous", None
        return "scored", winners.pop()
    if status == "ambiguous":
        return "ambiguous", None
    return "none", None


def group_names(row):
    """Return the diagnostic groups one row belongs to."""
    names = []
    if row["highconf"]:
        names.append("highconf")
        if row["corrected_alt2"]:
            names.append("corrected_alt2_highconf")
    if not row["highconf"] and not row["other_truth"]:
        if row["corrected_alt2"]:
            names.append("corrected_alt2_fp_proxies")
        names.append("all_fp_proxies")
    return names


def annotate(rows):
    """Attach derived classes, groups and the fixed diagnostic decision."""
    for row in rows:
        margin = row["evo_somatic_margin"]
        row["evo_class"] = ("somatic" if margin > 0 else "non_somatic") \
            if margin is not None else None
        resolution, argmax = resolve_ds(row)
        row["ds_resolution"] = resolution
        row["ds_argmax"] = argmax
        row["groups"] = group_names(row)
        suppressed = (row["baseline_pass"] and argmax in NON_SOMATIC_CLASSES)
        row["suppressed"] = suppressed
        row["proposed_pass"] = row["baseline_pass"] and not suppressed
        if not row["baseline_pass"]:
            row["abstention"] = None
        elif argmax is None:
            row["abstention"] = ("unresolved" if resolution == "ambiguous"
                                 else "unavailable")
        else:
            row["abstention"] = None
    return rows


def group_metrics(rows):
    """Return the per-group denominators and diagnostic counts."""
    metrics = {}
    for name in GROUP_NAMES:
        members = [row for row in rows if name in row["groups"]]
        baseline = [row for row in members if row["baseline_pass"]]
        proposed = [row for row in members if row["proposed_pass"]]
        removed = [row for row in baseline if not row["proposed_pass"]]
        losses = [row for row in removed if row["highconf"]]
        metrics[name] = {"rows": len(members),
                         "baseline_calls": len(baseline),
                         "proposed_calls": len(proposed),
                         "removed": len(removed),
                         "protected_losses": len(losses)}
    return metrics


def scope_rows(rows, name):
    """Return the rows of one reporting scope."""
    if name == "all":
        return list(rows)
    if name == "chr1":
        return [row for row in rows if row["key"][0] == "chr1"]
    return [row for row in rows if row["key"][0] != "chr1"]


def removed_keys(rows):
    """Return the exact removed keys of every group."""
    keys = {name: [] for name in GROUP_NAMES}
    for row in sorted(rows, key=sort_key):
        if row["baseline_pass"] and not row["proposed_pass"]:
            for name in row["groups"]:
                keys[name].append(list(row["key"]))
    return keys


def diagnostic(rows):
    """Summarize the fixed diagnostic over one row set."""
    baseline = [row for row in rows if row["baseline_pass"]]
    proposed = [row for row in rows if row["proposed_pass"]]
    abstained = [row for row in baseline if row["abstention"]]
    return {
        "baseline_calls": len(baseline),
        "proposed_calls": len(proposed),
        "removed": len(baseline) - len(proposed),
        "removed_keys": removed_keys(rows),
        "abstentions": {
            "total": len(abstained),
            "unavailable": sum(1 for row in abstained
                               if row["abstention"] == "unavailable"),
            "unresolved": sum(1 for row in abstained
                              if row["abstention"] == "unresolved"),
            "keys": [list(row["key"]) for row in sorted(abstained, key=sort_key)],
        },
    }


def sort_key(row):
    """Return the deterministic ordering key of one exact row."""
    chrom, position, ref, alt = row["key"]
    return (chrom, position, ref, alt)


def raw_summary(rows):
    """Summarize the paired raw EvoSomatic and DeepSomatic comparison."""
    paired = [row for row in rows
              if row["evo_class"] is not None and row["ds_argmax"] is not None]
    evo_somatic = [row for row in paired if row["evo_class"] == "somatic"]
    ds_somatic = [row for row in paired if row["ds_argmax"] == "Somatic"]
    return {
        "paired": len(paired),
        "evo_somatic_ds_non_somatic": sum(1 for row in paired
                                          if row["evo_class"] == "somatic"
                                          and row["ds_argmax"] != "Somatic"),
        "evo_non_somatic_ds_somatic": sum(1 for row in paired
                                          if row["evo_class"] != "somatic"
                                          and row["ds_argmax"] == "Somatic"),
        "both_somatic": sum(1 for row in paired
                            if row["evo_class"] == "somatic"
                            and row["ds_argmax"] == "Somatic"),
        "both_non_somatic": sum(1 for row in paired
                                if row["evo_class"] != "somatic"
                                and row["ds_argmax"] != "Somatic"),
    }


def final_stage(rows):
    """Summarize the final-stage call agreement."""
    baseline = [row for row in rows if row["baseline_pass"]]
    final = [row for row in rows if row["ds_final_pass"]]
    return {
        "evo_pass": len(baseline),
        "ds_pass": len(final),
        "exact_overlap": sum(1 for row in rows
                              if row["baseline_pass"] and row["ds_final_pass"]),
        "agree": sum(1 for row in rows
                     if row["baseline_pass"] == row["ds_final_pass"]),
        "disagree": sum(1 for row in rows
                        if row["baseline_pass"] != row["ds_final_pass"]),
    }


def deepsomatic_summary(rows):
    """Summarize the DeepSomatic stage and raw argmax counts."""
    by_status = {status: 0 for status in DS_STATUSES}
    argmax = {name: 0 for name in CLASSES}
    argmax["unresolved"] = 0
    ambiguous = 0
    for row in rows:
        by_status[row["ds_status"]] += 1
        if row["ds_argmax"] is None:
            if row["ds_resolution"] == "ambiguous":
                ambiguous += 1
                argmax["unresolved"] += 1
        else:
            argmax[row["ds_argmax"]] += 1
    return {"by_status": by_status, "argmax": argmax, "ambiguous": ambiguous}


def evo_summary(rows):
    """Summarize the EvoSomatic prepared stage."""
    by_status = {status: 0 for status in EVO_STATUSES}
    for row in rows:
        by_status[row["evo_status"]] += 1
    return {"prepared": by_status["scored"], "by_status": by_status}


def panel_gate(entry, metrics):
    """Evaluate the panel-level gate and its reasons."""
    reasons = []
    if not entry["raw_available"]:
        reasons.append("missing raw evidence")
    if metrics["highconf"]["protected_losses"] or \
            metrics["corrected_alt2_highconf"]["protected_losses"]:
        reasons.append("loss of protected truth")
    if metrics["corrected_alt2_fp_proxies"]["removed"] <= 0:
        reasons.append("no corrected ALT2 proxy reduction")
    return {"status": "hold" if reasons else "clear", "reasons": reasons}


def build_panel(entry):
    """Build one panel report section."""
    rows = annotate(entry["rows"])
    rows.sort(key=sort_key)
    metrics = group_metrics(rows)
    scopes = {}
    for name in ("all", "chr1", "other"):
        subset = scope_rows(rows, name)
        scopes[name] = {"rows": len(subset), "groups": group_metrics(subset),
                        "diagnostic": diagnostic(subset)}
    return {
        "panel": entry["panel"],
        "mode": entry["mode"],
        "raw_available": entry["raw_available"],
        "row_count": len(rows),
        "evo": evo_summary(rows),
        "deepsomatic": deepsomatic_summary(rows),
        "final_stage": final_stage(rows),
        "raw": raw_summary(rows),
        "groups": metrics,
        "scopes": scopes,
        "diagnostic": diagnostic(rows),
        "gate": panel_gate(entry, metrics),
        "rows": [{"key": list(row["key"]),
                  "highconf": row["highconf"],
                  "other_truth": row["other_truth"],
                  "corrected_alt2": row["corrected_alt2"],
                  "baseline_pass": row["baseline_pass"],
                  "proposed_pass": row["proposed_pass"],
                  "suppressed": row["suppressed"],
                  "abstention": row["abstention"],
                  "evo_status": row["evo_status"],
                  "evo_somatic_margin": row["evo_somatic_margin"],
                  "evo_class": row["evo_class"],
                  "ds_status": row["ds_status"],
                  "ds_probabilities": ([list(triple)
                                        for triple in row["ds_probabilities"]]
                                       if row["ds_probabilities"] else None),
                  "ds_argmax": row["ds_argmax"],
                  "ds_resolution": row["ds_resolution"],
                  "groups": list(row["groups"])}
                 for row in rows],
    }


def build(args):
    """Bind the ledger and build the paired score report."""
    payload = Path(args.ledger).read_bytes()
    sha256 = digest(payload)
    if sha256 != args.ledger_sha256:
        raise ValueError(f"checksum mismatch for {args.ledger}")
    entries = parse_ledger(payload)
    panels = {}
    for entry in entries:
        panels[f"{entry['panel']}/{entry['mode']}"] = build_panel(entry)
    reasons = []
    for name, panel in sorted(panels.items()):
        for reason in panel["gate"]["reasons"]:
            reasons.append(f"{name}: {reason}")
    return {
        "schema": SCHEMA,
        "reference": REFERENCE,
        "scope": {
            "observational": True,
            "training_authorized": False,
            "label_mutated": False,
            "exploratory_only": True,
            "independent_truth_claimed": False,
            "description": "descriptive paired native WES score diagnostic; no "
                           "threshold search, no label promotion, no independent "
                           "performance claim",
        },
        "training_authorized": False,
        "label_mutated": False,
        "inputs": {"ledger": {"path": str(args.ledger), "size": len(payload),
                              "sha256": sha256}},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "policy": {
            "required_row_fields": list(ROW_FIELDS),
            "evo_statuses": list(EVO_STATUSES),
            "ds_statuses": list(DS_STATUSES),
            "groups": list(GROUP_NAMES),
            "suppression_rule": "suppress an EvoSomatic baseline PASS only when "
                                "DeepSomatic has an unambiguous, unique winner "
                                "of Reference or Germline",
            "ambiguity_rule": "a tie within one occurrence or an inconsistent "
                              "winner across occurrences is ambiguous and never "
                              "suppresses",
            "abstention_rule": "a missing or ambiguous comparator never becomes "
                                "a nonsomatic prediction; the baseline call is "
                                "kept",
            "evo_margin_rule": "a positive somatic margin means Somatic; an "
                                "exact zero margin is non-Somatic",
            "scopes": ["all", "chr1", "other"],
        },
        "panels": panels,
        "gate": {"status": "hold" if reasons else "clear", "reasons": reasons},
    }


def run(args):
    """Write a fresh atomic report."""
    output = args.outdir.absolute()
    if os.path.lexists(output):
        raise ValueError("paired native score output directory must be fresh")
    report = build(args)
    output.mkdir(parents=True)
    handle, staged = tempfile.mkstemp(prefix=".report-", suffix=".json",
                                       dir=output)
    os.close(handle)
    Path(staged).write_text(
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8")
    os.replace(staged, output / "report.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ledger-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        parser.exit(2, f"paired native score diagnostic failed: {error}\n")


if __name__ == "__main__":
    main()
