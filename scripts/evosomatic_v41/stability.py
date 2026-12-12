"""Paired training-size differences on the identical validation candidates."""

import argparse
import json
from pathlib import Path

import numpy as np
from selection import encode, read_checked, require, write


def ap(values, y):
    # End-of-tie precision, integrated over each increment in recall.
    order = np.argsort(-values)
    ends = np.flatnonzero(np.r_[np.diff(values[order]) != 0, True])
    positives = np.cumsum(y[order])[ends]
    require(positives[-1] > 0, "no validation positives")
    return float(
        np.dot(np.diff(positives, prepend=0), positives / (ends + 1)) / positives[-1]
    )


def compare(root, study_sha):
    import io

    study = json.loads(read_checked(root / "study.json", study_sha))
    order = study["group_order"]
    valid = {order.index(s) for s in study["validation"]}
    axes = {}
    models = {}
    for arm, r in study["arms"].items():
        with np.load(
            io.BytesIO(read_checked(root / (arm + ".npz"), r["validation"])),
            allow_pickle=False,
        ) as raw:
            for field in ("group", "y", "evidence"):
                require(
                    np.array_equal(axes.setdefault(field, raw[field]), raw[field]),
                    "validation rows changed",
                )
            models[arm] = {key: raw[key] for key in ("dna", "joint")}
    groups = axes["group"]
    y = axes["y"] == 2
    snv = axes["evidence"][:, 0] == 0
    require(
        set(np.unique(groups)) == valid and len(valid) == 7 and y[snv].sum() == 83,
        "wrong validation set",
    )
    result = {}
    for key in ("dna", "joint"):
        contrasts = {}
        for donor in [None, *sorted(valid)]:
            use = snv if donor is None else snv & (groups != donor)
            scores = {k: ap(v[key][use], y[use]) for k, v in models.items()}
            if donor is None:
                require(
                    all(
                        abs(value - study["arms"][arm]["metrics"]["snv"][key]["ap"])
                        < 1e-12
                        for arm, value in scores.items()
                    ),
                    "metric mismatch",
                )
            for before, after in (("4", "12"), ("12", "29"), ("4", "29")):
                contrasts.setdefault(after + "-" + before, []).append(
                    scores[after] - scores[before]
                )
        result[key] = {
            k: {
                "delta": v[0],
                "deletion_range": [min(v[1:]), max(v[1:])],
                "positive_deletions": sum(d > 0 for d in v[1:]),
            }
            for k, v in contrasts.items()
        }
    print(
        write(
            root / "stability.json",
            encode({"study_sha256": study_sha, "paired_snv_ap": result}),
        ),
        result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("study_sha")
    args = parser.parse_args()
    compare(args.root, args.study_sha)
