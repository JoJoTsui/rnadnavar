#!/usr/bin/env python3
"""Run the existing technical fragment probes across fit-donor folds."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean
from tempfile import NamedTemporaryFile

import torch

from fit_wes_fragment_residual import fit_residual, predict_margin


ARMS = ("read_summary", "read_and_geometry", "length_strand_rule")


def binary_metrics(truth, prediction):
    """Report binary rates only for classes represented in this panel."""
    if len(truth) != len(prediction) or not (set(truth) | set(prediction)) <= {0, 1}:
        raise ValueError("expected equal-length binary sequences")
    tp = fn = tn = fp = 0
    for actual, predicted in zip(truth, prediction):
        if actual == 1 and predicted == 1:
            tp += 1
        elif actual == 1:
            fn += 1
        elif predicted == 1:
            fp += 1
        else:
            tn += 1
    sensitivity = tp / (tp + fn) if tp + fn else None
    specificity = tn / (tn + fp) if tn + fp else None
    return {
        "TP": tp, "FN": fn, "TN": tn, "FP": fp,
        "sensitivity": sensitivity, "specificity": specificity,
        "balanced_accuracy": (sensitivity + specificity) / 2 if tn + fp and tp + fn else None,
    }


def _pinned(path, expected):
    payload = path.read_bytes()
    if sha256(payload).hexdigest() != expected:
        raise ValueError(f"checksum mismatch for {path}")
    return json.loads(payload)


def validated_fit(dataset):
    """Validate all split identities before returning exclusively fit records."""
    if (dataset["task"] != "technical_same_fragment_for_two_ALT_observations"
            or dataset["biological_target"] is not None):
        raise ValueError("expected only technical fragment labels")
    identities = set()
    observed_donors = {}
    for split in ("fit", "held"):
        observed_donors[split] = set()
        for row in dataset["observations"][split]:
            if (row["split"] != split or row["biological_target"] is not None
                    or type(row["target"]) is not int or row["target"] not in (0, 1)
                    or row["equal_template_length_opposite_strand"] not in (0, 1)):
                raise ValueError("invalid split row or technical target")
            identity = (row["sample_id"], *row["key"])
            if identity in identities:
                raise ValueError("duplicate technical example")
            identities.add(identity)
            observed_donors[split].add(row["donor"])
        if sorted(observed_donors[split]) != sorted(dataset[f"{split}_donors"]):
            raise ValueError("declared and observed split donors differ")
    if observed_donors["fit"] & observed_donors["held"]:
        raise ValueError("fit/held donor overlap")
    return dataset["observations"]["fit"]


def folded_predictions(rows, baseline_width, geometry_width):
    widths = (("baseline_vector", baseline_width), ("geometry_vector", geometry_width))
    if any(len(row[field]) != size for row in rows for field, size in widths):
        raise ValueError("feature width differs from the declared schema")
    values = torch.tensor([row["baseline_vector"] + row["geometry_vector"] for row in rows],
                          dtype=torch.float64).log1p()
    if not torch.isfinite(values).all():
        raise ValueError("technical features must have finite transformed values")
    targets = torch.tensor([row["target"] for row in rows], dtype=torch.float64)
    folds = defaultdict(list)
    for i, row in enumerate(rows):
        folds[row["donor"]].append(i)
    predictions = []
    fold_details = {}
    for donor, testing in sorted(folds.items()):
        training = [i for i, row in enumerate(rows) if row["donor"] != donor]
        if not training or set(targets[training].tolist()) != {0, 1}:
            raise ValueError(f"fold {donor} lacks both training targets")
        train = values[training]
        center = train.mean(0)
        scale = train.std(0, correction=0)
        active = scale > 1e-12
        normalized = (values - center) / torch.where(active, scale, 1.0)
        normalized[:, ~active] = 0
        control = normalized.clone()
        control[:, baseline_width:] = 0
        margins = {}
        for arm, features in (("read_summary", control), ("read_and_geometry", normalized)):
            fit = fit_residual(torch.zeros_like(targets[training]), features[training], targets[training])
            margins[arm] = predict_margin(torch.zeros_like(targets[testing]), features[testing], fit).tolist()
        if any(not math.isfinite(score) for values in margins.values() for score in values):
            raise ValueError(f"nonfinite model margins in fold {donor}")
        fold_details[donor] = {
            "training_donors": sorted(set(folds) - {donor}),
            "training_rows": len(training), "test_rows": len(testing),
        }
        for offset, index in enumerate(testing):
            row = rows[index]
            predictions.append({
                "sample_id": row["sample_id"], "key": row["key"], "donor": donor,
                "target": row["target"],
                "predictions": {
                    **{arm: int(scores[offset] >= 0) for arm, scores in margins.items()},
                    "length_strand_rule": int(row["equal_template_length_opposite_strand"]),
                },
            })
    return predictions, fold_details


def metrics(rows):
    truth = [row["target"] for row in rows]
    return {arm: binary_metrics(truth, [row["predictions"][arm] for row in rows]) for arm in ARMS}


def report_metrics(predictions):
    donors = defaultdict(list)
    for row in predictions:
        donors[row["donor"]].append(row)
    donor_results = {donor: metrics(rows) for donor, rows in sorted(donors.items())}
    donor_macro = {}
    for arm in ARMS:
        rates = [scores[arm]["balanced_accuracy"] for scores in donor_results.values()
                 if scores[arm]["balanced_accuracy"] is not None]
        donor_macro[arm] = {"balanced_accuracy": mean(rates) if rates else None, "donor_count": len(rates)}
    return {"pooled": metrics(predictions), "by_donor": donor_results, "donor_macro": donor_macro}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("weights", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--dataset-sha256", required=True)
    parser.add_argument("--weights-sha256", required=True)
    args = parser.parse_args()
    script = Path(__file__)
    helper = script.with_name("fit_wes_fragment_residual.py")
    if any(args.output.resolve() == path.resolve() for path in (args.dataset, args.weights, helper, script)):
        parser.error("output must differ from the input paths")
    dataset = _pinned(args.dataset, args.dataset_sha256)
    weights = _pinned(args.weights, args.weights_sha256)
    helper_digest = sha256(helper.read_bytes()).hexdigest()
    if (helper_digest != weights["helper_sha256"] or weights["dataset_sha256"] != args.dataset_sha256
            or sorted(weights["fit_donors"]) != sorted(dataset["fit_donors"])
            or weights["fixed_zero_margin"] is not True):
        raise ValueError("the fit recipe does not match the frozen dataset and training helper")
    rows = validated_fit(dataset)
    if len(rows) != 170 or len(dataset["observations"]["held"]) != 38:
        raise ValueError("expected the original 170/38 split")
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    schema = dataset["feature_names"]
    predictions, folds = folded_predictions(rows, len(schema["baseline"]), len(schema["geometry"]))
    if len(predictions) != 170:
        raise RuntimeError("out-of-fold scoring is incomplete")
    report = {
        "dataset_sha256": args.dataset_sha256, "reference_sha256": dataset["reference_sha256"],
        "weights_sha256": args.weights_sha256, "helper_sha256": helper_digest,
        "torch": torch.__version__,
        "protocol": "fit-only leave-one-donor-out, fixed objective and zero logit cutoff",
        "fit_rows": len(rows), "fit_donors": len(folds),
        "separate_held_rows_scored": 0, "biological_training_targets": 0,
        "folds": folds, **report_metrics(predictions), "predictions": predictions,
    }
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=args.output.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
            stream.write("\n")
            stream.close()
            temporary.replace(args.output)
        finally:
            temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
