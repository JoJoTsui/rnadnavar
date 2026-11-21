#!/usr/bin/env python3
"""Fit exploratory evidence heads on released labels and replay fixed historical calls."""

import argparse
import csv
import hashlib
import io
import json
import math
import platform
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import torch

ALLELE_FIELDS = ("CHROM", "POS", "REF", "ALT")
READ_FIELDS = ("tumor_before_alt", "tumor_after_alt", "normal_depth", "normal_alt")
ARCHIVE_FLAGS = ("publisher_truth", "highconf_truth", "dna_called", "dna_rna_called")
COHORT_FIELDS = ("sample_id", "patient_id", "role", *ALLELE_FIELDS, "workflow_class", *READ_FIELDS)
ARCHIVE_FIELDS = (*ALLELE_FIELDS, *ARCHIVE_FLAGS, *READ_FIELDS)
MODES = ("dna", "dna_rna")
ROLES = ("fit", "calibration", "held")
CHROMOSOMES = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}
FEATURE_NAMES = (
    "log1p_raw_tumor_alt", "log1p_corrected_tumor_alt", "log1p_normal_alt",
    "log1p_normal_depth", "normal_observed",
)
HEADS = {"raw": (0,), "overlap": (0, 1), "normal": (0, 2, 3, 4), "combined": (0, 1, 2, 3, 4)}
STEPS, LEARNING_RATE, L2 = 240, 0.05, 0.01
MIN_NORMAL_DEPTH, MIN_NORMAL_ALT, MIN_REDUCTION_PERCENT = 20, 2, 20


@dataclass(frozen=True)
class Observation:
    allele: tuple[str, int, str, str]
    tumor_before_alt: int
    tumor_after_alt: int
    normal_depth: int | None
    normal_alt: int | None
    sample: str = ""
    patient: str = ""
    role: str = ""
    workflow_class: int | None = None
    publisher_truth: bool = False
    highconf_truth: bool = False
    dna_called: bool = False
    dna_rna_called: bool = False

    @property
    def features(self):
        return (
            math.log1p(self.tumor_before_alt), math.log1p(self.tumor_after_alt),
            math.log1p(self.normal_alt or 0), math.log1p(self.normal_depth or 0),
            float(self.normal_depth is not None),
        )


def read_input(path, expected, *, cohort):
    content = path.read_bytes()
    digest = hashlib.sha256(content).hexdigest()
    if digest != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")
    fields = COHORT_FIELDS if cohort else ARCHIVE_FIELDS
    reader = csv.DictReader(io.StringIO(content.decode("utf-8")), delimiter="\t", strict=True)
    if reader.fieldnames is None or set(reader.fieldnames) != set(fields) or len(reader.fieldnames) != len(fields):
        raise ValueError(f"unexpected TSV columns in {path}")
    observations = []
    patient_roles, sample_patients, keys = {}, {}, set()
    for row in reader:
        try:
            if None in row or None in row.values():
                raise ValueError("wrong number of columns")
            chrom, pos, ref, alt = (row[key] for key in ALLELE_FIELDS)
            position = int(pos)
            if (chrom not in CHROMOSOMES or position < 1 or len(ref) != 1 or len(alt) != 1
                    or ref not in "ACGT" or alt not in "ACGT" or ref == alt):
                raise ValueError("invalid exact SNV")
            before, after = (int(row[key]) for key in READ_FIELDS[:2])
            if min(before, after) < 0:
                raise ValueError("negative tumor ALT count")
            depth, support = (row[key] for key in READ_FIELDS[2:])
            if bool(depth) != bool(support):
                raise ValueError("normal depth and ALT must both be present or both blank")
            normal_depth, normal_alt = (int(depth), int(support)) if depth else (None, None)
            if normal_depth is not None and (normal_depth < 1 or not 0 <= normal_alt <= normal_depth):
                raise ValueError("invalid normal depth or ALT count")
            allele = (chrom, position, ref, alt)
            if cohort:
                sample, patient, role = (row[key] for key in ("sample_id", "patient_id", "role"))
                label = row["workflow_class"]
                if not sample or not patient or role not in ROLES or label not in {"0", "1", "2"}:
                    raise ValueError("invalid cohort identity, split role, or workflow class")
                if patient_roles.setdefault(patient, role) != role:
                    raise ValueError("patient occurs in multiple roles")
                if sample_patients.setdefault(sample, patient) != patient:
                    raise ValueError("sample maps to multiple patients")
                key = (sample, *allele)
                extra = {"sample": sample, "patient": patient, "role": role, "workflow_class": int(label)}
            else:
                if (any(row[field] not in {"0", "1"} for field in ARCHIVE_FLAGS)
                        or row["highconf_truth"] > row["publisher_truth"]
                        or all(row[field] == "0" for field in ("publisher_truth", "dna_called", "dna_rna_called"))):
                    raise ValueError("invalid archived truth or fixed-call flags")
                key = allele
                extra = {field: row[field] == "1" for field in ARCHIVE_FLAGS}
            if key in keys:
                raise ValueError("duplicate exact key")
            keys.add(key)
            observations.append(Observation(allele, before, after, normal_depth, normal_alt, **extra))
        except ValueError as error:
            raise ValueError(f"{path}:{reader.line_num}: {error}") from error
    if not observations:
        raise ValueError(f"empty input {path}")
    return observations, {"path": str(path.resolve()), "sha256": digest, "rows": len(observations)}


def linear_score(features, weight, intercept):
    # Reducing the feature axis avoids shape-dependent BLAS reductions when
    # an archive row equals a calibration row at the locked threshold.
    return (features * weight).sum(dim=1) + intercept


def fit_heads(cohort):
    fit = [row for row in cohort if row.role == "fit"]
    calibration = [i for i, row in enumerate(cohort) if row.role == "calibration" and row.workflow_class == 2]
    if not calibration or {row.workflow_class == 2 for row in fit} != {True, False}:
        raise ValueError("fit requires both binary classes and calibration requires a Somatic positive")
    if not any(row.role == "held" for row in cohort):
        raise ValueError("held cohort must be present")
    patient_classes = defaultdict(Counter)
    for row in fit:
        patient_classes[row.patient][row.workflow_class == 2] += 1
    weights = torch.tensor([
        1 / (len(patient_classes) * len(patient_classes[row.patient])
             * patient_classes[row.patient][row.workflow_class == 2]) for row in fit
    ], dtype=torch.float64)
    labels = torch.tensor([row.workflow_class == 2 for row in fit], dtype=torch.float64)
    all_features = torch.tensor([row.features for row in cohort], dtype=torch.float64)
    fit_features = torch.tensor([row.features for row in fit], dtype=torch.float64)
    heads, scores = {}, {}
    for name, indices in HEADS.items():
        raw = fit_features[:, indices]
        mean, scale = raw.mean(dim=0), raw.std(dim=0, unbiased=False)
        scale = torch.where(scale > 0, scale, torch.ones_like(scale))
        x = (raw - mean) / scale
        weight = torch.zeros(len(indices), requires_grad=True, dtype=torch.float64)
        bias = torch.zeros((), requires_grad=True, dtype=torch.float64)
        optimizer = torch.optim.Adam([weight, bias], lr=LEARNING_RATE, foreach=False)
        for _ in range(STEPS):
            optimizer.zero_grad()
            logits = linear_score(x, weight, bias)
            losses = torch.nn.functional.binary_cross_entropy_with_logits(logits, labels, reduction="none")
            loss = (losses * weights).sum() + L2 * weight.square().sum() / 2
            loss.backward()
            optimizer.step()
        with torch.no_grad():
            logits = linear_score((all_features[:, indices] - mean) / scale, weight, bias)
            if not torch.isfinite(logits).all() or not torch.isfinite(loss):
                raise ValueError(f"nonfinite fitted {name} head")
            scores[name] = logits.tolist()
            heads[name] = {
                "features": [FEATURE_NAMES[i] for i in indices], "mean": mean.tolist(),
                "scale": scale.tolist(), "weight": weight.tolist(), "intercept": bias.item(),
                "threshold": min(scores[name][i] for i in calibration), "last_step_objective": loss.item(),
            }
    return heads, scores


def normal_state(row):
    if row.normal_depth is None:
        return "unobserved"
    return "shallow" if row.normal_depth < MIN_NORMAL_DEPTH else "adequate"


def held_metrics(cohort, scores, heads):
    groups = {"held": [i for i, row in enumerate(cohort) if row.role == "held"]}
    for i in groups["held"]:
        row = cohort[i]
        groups.setdefault(f"patient:{row.patient}", []).append(i)
        groups.setdefault(f"normal:{normal_state(row)}", []).append(i)
    output = {}
    for group, indices in groups.items():
        truth = {i for i in indices if cohort[i].workflow_class == 2}
        decisions = {name: {i for i in indices if scores[name][i] >= head["threshold"]}
                     for name, head in heads.items()}
        baseline = decisions["raw"]
        output[group] = {"rows": len(indices), "workflow_positives": len(truth), "heads": {}}
        for name, pred in decisions.items():
            output[group]["heads"][name] = {
                "tp": len(pred & truth), "fp": len(pred - truth), "fn": len(truth - pred),
                "tp_gained_vs_raw": len((pred - baseline) & truth),
                "tp_lost_vs_raw": len((baseline - pred) & truth),
                "fp_gained_vs_raw": len(pred - baseline - truth),
                "fp_removed_vs_raw": len(baseline - pred - truth),
            }
    return output


def archive_replay(rows, scores, heads):
    truth = {i for i, row in enumerate(rows) if row.publisher_truth}
    highconf = {i for i, row in enumerate(rows) if row.highconf_truth}
    alt2 = {i for i, row in enumerate(rows) if row.tumor_after_alt == 2}
    strata = {"SNV": set(range(len(rows))), "HighConf": highconf, "ALT2": alt2}
    arms, gate = {}, {name: True for name in heads}
    for mode in MODES:
        baseline = {i for i, row in enumerate(rows) if getattr(row, f"{mode}_called")}
        comparator = {i for i in baseline if not (
            rows[i].normal_depth is not None and rows[i].normal_depth >= MIN_NORMAL_DEPTH
            and rows[i].normal_alt >= MIN_NORMAL_ALT
        )}
        decisions = {"baseline": baseline, "native_normal": comparator}
        decisions.update({name: {i for i in baseline if scores[name][i] >= head["threshold"]}
                          for name, head in heads.items()})
        for name, keep in decisions.items():
            removed = baseline - keep
            metrics = {
                "SNV": {"tp": len(keep & truth), "fp": len(keep - truth), "fn": len(truth - keep)},
                "HighConf": {"tp": len(keep & highconf), "fn": len(highconf - keep)},
                "ALT2": {"tp": len(keep & truth & alt2), "fp": len((keep & alt2) - truth),
                         "fn": len((truth & alt2) - keep)},
            }
            remaining_comparator_fp = len(comparator - truth)
            fp_gain = remaining_comparator_fp - metrics["SNV"]["fp"]
            mode_gate = (bool(baseline & truth) and not removed & truth and remaining_comparator_fp > 0
                         and 100 * fp_gain >= MIN_REDUCTION_PERCENT * remaining_comparator_fp)
            if name in gate:
                gate[name] &= mode_gate
            arms.setdefault(mode, {})[name] = {
                "metrics": metrics, "lost_truth": sorted(rows[i].allele for i in removed & truth),
                "lost_highconf_truth": sorted(rows[i].allele for i in removed & highconf),
                "removed_fp": len(removed - truth), "fp_improvement_vs_native_normal": fp_gain,
                "meets_exploratory_archive_gate": mode_gate,
            }
    return {
        "rows": len(rows), "truth_denominators": {name: len(indices & truth) for name, indices in strata.items()},
        "normal_coverage": dict(Counter(normal_state(row) for row in rows)), "arms": arms, "both_modes_gate": gate,
    }


def write_scores(path, cohort, archive, cohort_scores, archive_scores):
    header = ("frame", *COHORT_FIELDS[:3], *ALLELE_FIELDS, "workflow_class", *ARCHIVE_FLAGS, *READ_FIELDS,
              *(f"{name}_logit" for name in HEADS))
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for frame, rows, scores in (("cohort", cohort, cohort_scores), ("archive", archive, archive_scores)):
            for i, row in enumerate(rows):
                flags = [int(getattr(row, field)) if frame == "archive" else "" for field in ARCHIVE_FLAGS]
                writer.writerow((frame, row.sample, row.patient, row.role, *row.allele,
                                 row.workflow_class, *flags, *(getattr(row, field) for field in READ_FIELDS),
                                 *(scores[name][i] for name in HEADS)))


def run(args):
    root = args.optimization_root.resolve()
    if (not (root / ".venv").is_dir() or (root / ".venv").resolve() != Path(sys.prefix).resolve()):
        raise ValueError("run with the requested optimization checkout's .venv/bin/python")
    revision = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
    outdir = args.outdir.absolute()
    if outdir.exists() or outdir.is_symlink():
        raise ValueError("output directory must be fresh")
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    cohort, cohort_binding = read_input(args.cohort, args.cohort_sha256, cohort=True)
    heads, cohort_scores = fit_heads(cohort)
    archive, archive_binding = read_input(args.archive, args.archive_sha256, cohort=False)
    features = torch.tensor([row.features for row in archive], dtype=torch.float64)
    archive_scores = {}
    for name, indices in HEADS.items():
        model = heads[name]
        mean, scale, weight = (torch.tensor(model[k], dtype=torch.float64) for k in ("mean", "scale", "weight"))
        logits = linear_score((features[:, indices] - mean) / scale, weight, model["intercept"])
        if not torch.isfinite(logits).all():
            raise ValueError(f"nonfinite archived {name} scores")
        archive_scores[name] = logits.tolist()
    report = {
        "schema": "wes_alt2_exploratory_evidence_heads.v1", "reference": "GRCh38",
        "scope": "Existing-label evidence-only heads with retrospective WES veto replay",
        "primary_pilot_training_approved": False, "eligible_for_g3": False,
        "environment": {"optimization_root": str(root), "optimization_head": revision, "torch": torch.__version__,
                        "python": platform.python_version(), "device": "cpu", "dtype": "float64", "threads": 1},
        "inputs": {"cohort": cohort_binding, "archive": archive_binding},
        "implementation_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "fit": {"optimizer": "Adam", "steps": STEPS, "learning_rate": LEARNING_RATE, "l2": L2,
                "weighting": "equal donor mass, equally split between observed binary classes within donor",
                "initialization": "all-zero", "score": "logit",
                "threshold": "minimum calibration Somatic logit, inclusive"},
        "split": {role: {"patients": sorted({row.patient for row in cohort if row.role == role}),
                         "classes": dict(Counter(row.workflow_class for row in cohort if row.role == role))}
                  for role in ROLES},
        "heads": heads, "held": held_metrics(cohort, cohort_scores, heads),
        "archive": archive_replay(archive, archive_scores, heads),
    }
    with tempfile.TemporaryDirectory(prefix=".evidence-heads-", dir=outdir.parent) as temp:
        stage = Path(temp) / "report"
        stage.mkdir()
        scores = stage / "scored.tsv"
        write_scores(scores, cohort, archive, cohort_scores, archive_scores)
        report["outputs"] = {"scored.tsv": {"rows": len(cohort) + len(archive),
                                             "sha256": hashlib.sha256(scores.read_bytes()).hexdigest()}}
        (stage / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
        if outdir.exists() or outdir.is_symlink():
            raise ValueError("output directory must be fresh")
        stage.rename(outdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cohort", "archive", "optimization-root", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    for name in ("cohort", "archive"):
        parser.add_argument(f"--{name}-sha256", required=True)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, OverflowError, csv.Error, subprocess.CalledProcessError) as error:
        parser.exit(2, f"evidence head study failed: {error}\n")


if __name__ == "__main__":
    main()
