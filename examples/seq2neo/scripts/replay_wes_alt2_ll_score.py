#!/usr/bin/env python3
"""Freeze one LL score floor and replay the frozen decision on IL and FD.

The rule is fixed. One row is one frozen-head-retained, called,
corrected-ALT2 allele in one mode. Its score is the raw somatic log odds
minus the observed normal evidence penalty:

    score = log_odds - log1p(one-sided binomial log-likelihood ratio)

A row with no normal observation is always kept. Otherwise, for counts
x of n, the ratio evidence is zero when x/n <= 0.01 and otherwise
x*ln((x/n)/0.01) + (n-x)*ln((1-x/n)/0.99), with zero times log zero
taken as zero. A single floor is fitted from the minimum score across
the observed-normal protected LL rows of both modes. Rows scored
strictly below the floor are removed; ties are kept.

The panel input is a SHA-256-bound JSON document with a ``reference`` of
``GRCh38``, a ``panel`` of ``LL``, ``IL`` or ``FD`` and a list of
``rows``. Every row carries the canonical distinct A/C/G/T SNV key
``[contig, 1-based pos, ref, alt]``, a ``mode`` of ``dna`` or
``dna_rna``, a ``group`` of ``protected`` or ``proxy``, a finite
``log_odds`` and the jointly null or nonnegative integer ``normal_depth``
and ``normal_alt`` with ``0 < depth`` and ``alt <= depth``. Unrelated
fields are ignored and never used.

``fit`` accepts only LL and writes a fresh atomic ``policy.json`` and
``report.json``. The policy binds the method, the schema, the floor, the
fit panel and the fit input hash. ``apply`` accepts only IL or FD,
requires the separately bound policy and writes a fresh atomic
``report.json`` with per-mode proxy and protected denominators, the exact
removed keys, the missing normal counts and the pass booleans.

The reports carry no overall qualification verdict for LL or IL. Only FD
reports a technical pass: zero protected removals and at least 20%
proxy reduction in both modes.
"""

import argparse
import hashlib
import json
import math
import os
import platform
import tempfile
from pathlib import Path

METHOD = "wes_alt2_ll_score_replay"
REPORT_SCHEMA = "wes_alt2_ll_score_replay.v1"
POLICY_SCHEMA = "wes_alt2_ll_score_policy.v1"
REFERENCE = "GRCh38"
PANELS = ("LL", "IL", "FD")
FIT_PANEL = "LL"
APPLY_PANELS = ("IL", "FD")
GROUPS = ("protected", "proxy")
MODES = ("dna", "dna_rna")
REQUIRED_MODES = {"LL": ("dna", "dna_rna"), "IL": ("dna",), "FD": ("dna", "dna_rna")}
BASES = ("A", "C", "G", "T")
BASELINE = 0.01
COMPLEMENT = 0.99
ROW_FIELDS = ("key", "mode", "group", "log_odds", "normal_depth", "normal_alt")
POLICY_FIELDS = ("schema", "method", "reference", "floor", "fit")
FIT_FIELDS = ("panel", "input_sha256", "rows", "assessable_protected")


def digest(payload):
    """Return the SHA-256 hex digest of one payload."""
    return hashlib.sha256(payload).hexdigest()


def read_bound(path, expected):
    """Read one bound input and verify its declared SHA-256."""
    payload = Path(path).read_bytes()
    sha256 = digest(payload)
    if sha256 != expected:
        raise ValueError(f"checksum mismatch for {path}")
    return payload, {"path": str(path), "size": len(payload), "sha256": sha256}


def canonical_key(raw):
    """Validate and normalize one exact allele key."""
    if not isinstance(raw, list) or len(raw) != 4:
        raise ValueError(f"expected a four-element allele key, got {raw!r}")
    contig, position, ref, alt = raw
    if not isinstance(contig, str) or not contig:
        raise ValueError(f"invalid canonical SNV {raw!r}")
    if type(position) is not int or position < 1:
        raise ValueError(f"invalid canonical SNV {raw!r}")
    if ref not in BASES or alt not in BASES or ref == alt:
        raise ValueError(f"invalid canonical SNV {raw!r}")
    return (contig, position, ref, alt)


def finite_number(value, label):
    """Accept only a finite JSON number for one numeric field."""
    if type(value) is bool or not isinstance(value, (int, float)):
        raise ValueError(f"expected a finite number for {label}")
    if not math.isfinite(value):
        raise ValueError(f"expected a finite number for {label}")
    return float(value)


def parse_counts(depth, alt, key):
    """Validate the jointly null or nonnegative integer normal counts."""
    if depth is None and alt is None:
        return None, None
    if depth is None or alt is None:
        raise ValueError(f"normal_depth and normal_alt must be jointly null for {key}")
    if type(depth) is not int or type(alt) is not int:
        raise ValueError(f"expected nonnegative integer normal counts for {key}")
    if depth <= 0 or alt < 0 or alt > depth:
        raise ValueError(f"expected nonnegative integer normal counts for {key}")
    return depth, alt


def parse_panel(payload, expected_panels):
    """Parse one bound panel document into validated row records."""
    document = json.loads(payload.decode("utf-8"))
    if not isinstance(document, dict):
        raise ValueError("expected a panel object")
    if document.get("reference") != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} panel")
    panel = document.get("panel")
    if panel not in PANELS:
        raise ValueError(f"unexpected panel {panel!r}")
    if panel not in expected_panels:
        raise ValueError(f"panel {panel} is not accepted here, expected one of {list(expected_panels)}")
    rows = document.get("rows")
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty panel row list")
    records = []
    seen_modes = set()
    groups_by_key = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected panel row objects")
        for field in ROW_FIELDS:
            if field not in row:
                raise ValueError(f"missing {field} field")
        key = canonical_key(row["key"])
        mode = row["mode"]
        if mode not in MODES:
            raise ValueError(f"unexpected mode {mode!r} for {key}")
        if panel == "IL" and mode != "dna":
            raise ValueError(f"the IL panel is DNA only, got mode {mode!r} for {key}")
        group = row["group"]
        if group not in GROUPS:
            raise ValueError(f"unexpected group {group!r} for {key}")
        log_odds = finite_number(row["log_odds"], f"log_odds of {key}")
        depth, alt = parse_counts(row["normal_depth"], row["normal_alt"], key)
        if (key, mode) in seen_modes:
            raise ValueError(f"duplicate panel allele {key} in mode {mode}")
        seen_modes.add((key, mode))
        previous = groups_by_key.setdefault(key, group)
        if previous != group:
            raise ValueError(f"conflicting group for panel allele {key}")
        records.append({
            "key": key,
            "mode": mode,
            "group": group,
            "log_odds": log_odds,
            "normal_depth": depth,
            "normal_alt": alt,
        })
    required = REQUIRED_MODES[panel]
    for mode in required:
        members = [record for record in records if record["mode"] == mode]
        if not members:
            raise ValueError(f"panel {panel} has no rows in mode {mode}")
        for group in GROUPS:
            if not any(record["group"] == group for record in members):
                raise ValueError(f"panel {panel} has no {group} rows in mode {mode}")
    return panel, records


def ratio_evidence(alt, depth):
    """Return the one-sided binomial log-likelihood ratio evidence."""
    fraction = alt / depth
    if fraction <= BASELINE:
        return 0.0
    total = alt * math.log(fraction / BASELINE)
    remaining = depth - alt
    if remaining > 0:
        total += remaining * math.log((remaining / depth) / COMPLEMENT)
    return max(0.0, total)


def score_of(record):
    """Return the frozen score of one row, or None without normal evidence."""
    if record["normal_depth"] is None:
        return None
    evidence = ratio_evidence(record["normal_alt"], record["normal_depth"])
    return record["log_odds"] - math.log1p(evidence)


def assessable_protected(records, modes):
    """Count observed-normal protected rows in each required mode."""
    counts = {}
    for mode in modes:
        counts[mode] = sum(
            1 for record in records
            if record["mode"] == mode
            and record["group"] == "protected"
            and record["normal_depth"] is not None
        )
    return counts


def fit_floor(records, modes):
    """Fit the single floor from the observed-normal protected rows."""
    counts = assessable_protected(records, modes)
    for mode, count in counts.items():
        if count < 1:
            raise ValueError(f"no assessable protected row in mode {mode}")
    scores = [score_of(record) for record in records
              if record["group"] == "protected" and record["normal_depth"] is not None]
    return min(scores), counts


def mode_summary(records, mode, floor):
    """Summarize one mode population under the frozen decision."""
    members = [record for record in records if record["mode"] == mode]
    summary = {
        "proxies": 0,
        "protected": 0,
        "proxy_removed_keys": [],
        "protected_removed_keys": [],
        "missing_normal_proxies": 0,
        "missing_normal_protected": 0,
    }
    for record in sorted(members, key=lambda item: item["key"]):
        group = record["group"]
        label = "proxies" if group == "proxy" else "protected"
        summary[label] += 1
        score = score_of(record)
        if score is None:
            summary[f"missing_normal_{label}"] += 1
            continue
        if score < floor:
            summary[f"{group}_removed_keys"].append(list(record["key"]))
    return summary


def mode_pass(summary):
    """Evaluate the frozen FD technical gate for one mode."""
    proxies = summary["proxies"]
    protected = summary["protected"]
    removed = len(summary["proxy_removed_keys"])
    protected_removed = len(summary["protected_removed_keys"])
    reduction_met = proxies > 0 and removed * 5 >= proxies
    return bool(protected_removed == 0 and reduction_met and proxies > 0 and protected > 0)


def build_report(panel, records, floor, counts, binding, policy_binding=None):
    """Build the frozen replay report for one panel."""
    modes = {}
    for mode in REQUIRED_MODES[panel]:
        summary = mode_summary(records, mode, floor)
        summary["pass"] = mode_pass(summary)
        modes[mode] = summary
    report = {
        "schema": REPORT_SCHEMA,
        "method": METHOD,
        "reference": REFERENCE,
        "panel": panel,
        "scope": {"donor": "same_donor"},
        "inputs": {"panel": binding},
        "implementation": {"script_sha256": digest(Path(__file__).read_bytes())},
        "runtime": {"python": platform.python_version()},
        "floor": floor,
        "modes": modes,
        "technical_pass": None,
    }
    if policy_binding is not None:
        report["inputs"]["policy"] = policy_binding
    if panel == FIT_PANEL:
        report["fit"] = {
            "panel": FIT_PANEL,
            "input_sha256": binding["sha256"],
            "rows": len(records),
            "assessable_protected": counts,
            "floor": floor,
        }
    if panel == "FD":
        report["technical_pass"] = all(modes[mode]["pass"] for mode in modes)
    return report


def build_policy(records, floor, counts, binding):
    """Build the bound policy that the apply step replays."""
    return {
        "schema": POLICY_SCHEMA,
        "method": METHOD,
        "reference": REFERENCE,
        "floor": floor,
        "fit": {
            "panel": FIT_PANEL,
            "input_sha256": binding["sha256"],
            "rows": len(records),
            "assessable_protected": counts,
        },
    }


def parse_policy(payload):
    """Parse and verify the bound policy document."""
    policy = json.loads(payload.decode("utf-8"))
    if not isinstance(policy, dict):
        raise ValueError("expected a policy object")
    for field in POLICY_FIELDS:
        if field not in policy:
            raise ValueError(f"missing {field} in policy")
    if policy["schema"] != POLICY_SCHEMA:
        raise ValueError(f"unexpected policy schema {policy['schema']!r}")
    if policy["method"] != METHOD:
        raise ValueError(f"unexpected policy method {policy['method']!r}")
    if policy["reference"] != REFERENCE:
        raise ValueError(f"expected a {REFERENCE} policy")
    floor = policy["floor"]
    if type(floor) is bool or not isinstance(floor, (int, float)) or not math.isfinite(floor):
        raise ValueError("policy floor must be a finite number")
    fit = policy["fit"]
    if not isinstance(fit, dict):
        raise ValueError("expected policy fit metadata")
    for field in FIT_FIELDS:
        if field not in fit:
            raise ValueError(f"missing {field} in policy fit metadata")
    if fit["panel"] != FIT_PANEL:
        raise ValueError(f"unexpected policy fit panel {fit['panel']!r}")
    sha256 = fit["input_sha256"]
    if (not isinstance(sha256, str) or len(sha256) != 64
            or any(character not in "0123456789abcdef" for character in sha256)):
        raise ValueError("policy fit metadata needs a SHA-256 input hash")
    if type(fit["rows"]) is not int or fit["rows"] < 1:
        raise ValueError("policy fit metadata needs a positive row count")
    counts = fit["assessable_protected"]
    if not isinstance(counts, dict):
        raise ValueError("policy fit metadata needs assessable protected counts")
    for mode in REQUIRED_MODES[FIT_PANEL]:
        count = counts.get(mode)
        if type(count) is not int or count < 1:
            raise ValueError(f"policy fit metadata needs assessable protected rows in mode {mode}")
    return float(floor)


def write_outdir(outdir, documents):
    """Write a fresh atomic output directory."""
    output = Path(outdir).absolute()
    if os.path.lexists(output):
        raise ValueError("LL score replay output directory must be fresh")
    with tempfile.TemporaryDirectory(prefix=".ll-score-replay-", dir=output.parent) as directory:
        stage = Path(directory) / "result"
        stage.mkdir()
        for name, document in documents.items():
            (stage / name).write_text(
                json.dumps(document, indent=2, sort_keys=True, allow_nan=False) + "\n",
                encoding="utf-8")
        if os.path.lexists(output):
            raise ValueError("LL score replay output directory must be fresh")
        os.rename(stage, output)


def run_fit(args):
    """Fit the single LL floor and write the bound policy and report."""
    payload, binding = read_bound(args.panel, args.panel_sha256)
    panel, records = parse_panel(payload, (FIT_PANEL,))
    floor, counts = fit_floor(records, REQUIRED_MODES[panel])
    policy = build_policy(records, floor, counts, binding)
    report = build_report(panel, records, floor, counts, binding)
    write_outdir(args.outdir, {"policy.json": policy, "report.json": report})


def run_apply(args):
    """Replay the frozen LL decision on IL or FD."""
    payload, binding = read_bound(args.panel, args.panel_sha256)
    policy_payload, policy_binding = read_bound(args.policy, args.policy_sha256)
    floor = parse_policy(policy_payload)
    panel, records = parse_panel(payload, APPLY_PANELS)
    report = build_report(panel, records, floor, None, binding, policy_binding)
    write_outdir(args.outdir, {"report.json": report})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name, handler in (("fit", run_fit), ("apply", run_apply)):
        subparser = subparsers.add_parser(name, allow_abbrev=False)
        subparser.add_argument("--panel", type=Path, required=True)
        subparser.add_argument("--panel-sha256", required=True)
        subparser.add_argument("--outdir", type=Path, required=True)
        if name == "apply":
            subparser.add_argument("--policy", type=Path, required=True)
            subparser.add_argument("--policy-sha256", required=True)
        subparser.set_defaults(handler=handler)
    args = parser.parse_args(argv)
    try:
        args.handler(args)
    except (OSError, ValueError, TypeError, KeyError, OverflowError) as error:
        parser.exit(2, f"LL score replay failed: {error}\n")


if __name__ == "__main__":
    main()
