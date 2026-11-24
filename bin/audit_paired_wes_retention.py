#!/usr/bin/env python3
"""Compare selected FP proxies at full protected-call retention by library."""

from argparse import ArgumentParser
from collections.abc import Sequence
from hashlib import sha256
import json
import math
from pathlib import Path
from tempfile import NamedTemporaryFile


CLASSES = ("Reference", "Germline", "Somatic")
PANELS = ("LL", "IL")


def full_retention(protected: Sequence[float], proxies: Sequence[float]) -> tuple[float, int, int, int]:
    """Return cutoff, retained proxies, and proxy/protected ties."""
    if not protected:
        raise ValueError("no protected alleles")
    if any(not math.isfinite(score) for scores in (protected, proxies) for score in scores):
        raise ValueError("retention scores must be finite")
    cutoff = min(protected)
    return (cutoff, sum(score >= cutoff for score in proxies),
            sum(score == cutoff for score in proxies), protected.count(cutoff))


def _identity(row):
    chrom, position, ref, alt = row["key"]
    if (not isinstance(chrom, str) or not chrom or type(position) is not int or position < 1
            or ref not in {"A", "C", "G", "T"} or alt not in {"A", "C", "G", "T"} or ref == alt):
        raise ValueError("expected an exact SNV identity")
    return row["panel"], chrom, position, ref, alt


def _unique(rows):
    indexed = {}
    for row in rows:
        identity = _identity(row)
        if identity in indexed:
            raise ValueError(f"duplicate paired identity {identity}")
        indexed[identity] = row
    return indexed


def _margin(logits, called):
    if len(logits) != len(CLASSES) or any(not math.isfinite(value) for value in logits):
        raise ValueError("expected finite R/G/S logits")
    if CLASSES[max(range(len(CLASSES)), key=logits.__getitem__)] != called:
        raise ValueError("class disagrees with logits")
    return logits[2] - max(logits[:2])


def _arm(groups):
    protected = groups["protected"]
    proxies = groups["fp_proxy"]
    cutoff, kept, tied_fp, tied_pos = full_retention(
        [score for score, _ in protected], [score for score, _ in proxies],
    )
    return {
        "argmax_protected_retained": sum(called == "Somatic" for _, called in protected),
        "argmax_proxies_retained": sum(called == "Somatic" for _, called in proxies),
        "in_sample_full_retention_cutoff": cutoff,
        "in_sample_full_retention_proxies_retained": kept,
        "in_sample_full_retention_proxies_tied": tied_fp,
        "in_sample_full_retention_protected_tied": tied_pos,
    }


def evaluate(evaluation_rows, archive_rows):
    """Check exact input membership and audit selected outcome changes."""
    pairs = _unique(evaluation_rows)
    original = _unique(row for row in archive_rows if row["panel"] in PANELS)
    if pairs.keys() != original.keys():
        raise ValueError("paired and archived allele universes differ")
    panels = {}
    for panel in PANELS:
        groups = {
            arm: {"protected": [], "fp_proxy": []}
            for arm in ("unchanged", "mate_removal", "neutral")
        }
        max_logit_drift = 0.0
        for identity, row in pairs.items():
            if identity[0] != panel:
                continue
            record = original[identity]
            if any(row[field] != record[field] for field in ("donor", "group", "expected", "unchanged", "fragment")):
                raise ValueError("paired row disagrees with the archive")
            if (row["donor"] != "SEQC2-HCC1395" or row["expected"] != "Somatic"
                    or row["group"] not in {"protected", "fp_proxy"}
                    or "training_target" not in row or row["training_target"] is not None
                    or row.get("biological_target") is not None):
                raise ValueError("invalid study group or nonempty target")
            unchanged, removed = row["unchanged"], row["fragment"]
            if unchanged["stage"] != "scored" or removed["stage"] != "scored" or unchanged["class"] != "Somatic":
                raise ValueError("expected paired scored rows with baseline Somatic calls")
            use = row["group"]
            for arm, entry in (("unchanged", unchanged), ("mate_removal", removed)):
                call = entry["class"]
                groups[arm][use].append((_margin(entry["logits"], call), call))
            neutral, baseline = row["replay_logits"], unchanged["logits"]
            neutral_margin = _margin(neutral, "Somatic")
            for value, exact in zip(neutral, baseline):
                if abs(value - exact) > 2e-6 + 1e-5 * abs(exact):
                    raise ValueError("neutral replay logit differs from the archive")
                max_logit_drift = max(max_logit_drift, abs(value - exact))
            groups["neutral"][use].append((neutral_margin, "Somatic"))

        arms = {arm: _arm(values) for arm, values in groups.items()}
        frozen = arms["unchanged"]
        for value in arms.values():
            value["argmax_protected_losses"] = frozen["argmax_protected_retained"] - value["argmax_protected_retained"]
            value["argmax_proxies_removed"] = frozen["argmax_proxies_retained"] - value["argmax_proxies_retained"]
            value["full_retention_delta_vs_unchanged"] = (
                value["in_sample_full_retention_proxies_retained"]
                - frozen["in_sample_full_retention_proxies_retained"]
            )
        panels[panel] = {
            "selected_protected": len(groups["unchanged"]["protected"]),
            "selected_fp_proxies": len(groups["unchanged"]["fp_proxy"]),
            "max_absolute_neutral_archive_logit_delta": max_logit_drift,
            "arms": arms,
        }
    return panels


def _read_pinned(path, expected):
    payload = path.read_bytes()
    if sha256(payload).hexdigest() != expected:
        raise ValueError(f"checksum mismatch for {path}")
    return json.loads(payload)


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ("evaluation", "archive", "parity_receipt", "output"):
        parser.add_argument(name, type=Path)
    for name in ("evaluation", "archive", "parity-receipt"):
        parser.add_argument(f"--{name}-sha256", required=True)
    args = parser.parse_args()
    inputs = (args.evaluation, args.archive, args.parity_receipt)
    if any(args.output.resolve() == path.resolve() for path in inputs):
        parser.error("output must be distinct from the input archives")
    evaluation = _read_pinned(args.evaluation, args.evaluation_sha256)
    archive = _read_pinned(args.archive, args.archive_sha256)
    parity = _read_pinned(args.parity_receipt, args.parity_receipt_sha256)
    if (parity["paired_logits_and_all_output_tensors_bit_exact"] != 135
            or parity["somatic_model_fitted"] or parity["training_targets"] != 0
            or len(evaluation["rows"]) != 35
            or evaluation["stress_source_sha256"] != args.archive_sha256
            or evaluation["reference_sha256"] != archive["reference"]["reference_sha256"]
            or evaluation["checkpoint_sha256"] != archive["checkpoint_sha256"]):
        raise ValueError("replay did not verify the frozen zero-projection contract")
    report = {
        "panel": "Selected baseline Somatic SNVs, one donor, two libraries",
        "use": "Retrospective full-retention ranking diagnostic",
        "inputs_sha256": {
            "evaluation": args.evaluation_sha256, "archive": args.archive_sha256,
            "parity_receipt": args.parity_receipt_sha256,
        },
        "reference_sha256": evaluation["reference_sha256"],
        "checkpoint_sha256": evaluation["checkpoint_sha256"],
        "training_targets": 0,
        "panels": evaluate(evaluation["rows"], archive["rows"]),
    }
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=args.output.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
            stream.close()
            temporary.replace(args.output)
        finally:
            temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
