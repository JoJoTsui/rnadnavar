"""Compare nested training sets against the same seven validation donors on one device."""

import argparse
import io
import os
from pathlib import Path

import numpy as np
from selection import digest, encode, require, write
from stage import load_development

# EvoSomatic_Pileup 60658a89, checked against the archived pilot study.
CODE = {
    "contrast_cohort": "4988a6e899fb44bd03383087641c3beebf0111e87a47350dc39555028849f89e",
    "contrast_extract": "84a4fb5216eeffbaaf752ba65022703b26c76147ddb41aa1f11533b10d6bfc06",
    "contrast_data": "e3685c33313c6c20d627a6973997bf752347fa2e0a858670d42e5fdca8978ed8",
    "contrast_model": "054a44e205b8094018483f223edb02577e5a755151a60084d92dc0d8a2f648b2",
    "contrast_metrics": "89f89edf995beb13b5d19dfb8c0695b20023ba0f0247cbc169ab87e8bdec6037",
    "contrast_fit": "99e472f9f288250f3323579182c4635179623f26d6e91a2a541f1189a343bb14",
}


def materialize(batch, records, fit, device):
    # The original load_design iterates a fixed 16-person roster. Keep its feature
    # functions and use the authenticated v4.1 order for group indices instead.
    n = sum(row["n"] for _, row, _ in batch.values())
    evidence = np.empty((n, 6), np.uint32)
    y = np.empty(n, np.int8)
    groups = np.empty(n, np.uint8)
    dna = None
    end = 0
    for i, (name, entry) in enumerate(batch.items()):
        start = end
        for _, part in fit.parts(entry):
            labels = part["label"]
            if not len(labels):
                continue
            sl = slice(end, end + len(labels))
            geom = fit.geometry(part["sites"])
            tumor, normal = part["tumor"], part["normal"]
            evidence[sl] = np.column_stack(
                [
                    geom[:, 0] >= 6,
                    tumor[:, 2],
                    tumor[:, 1:4].sum(1),
                    part["rna"][:, 0],
                    normal[:, 2],
                    normal[:, 1:4].sum(1),
                ]
            )
            d, r = fit.make_features(part, geom, device)
            if dna is None:
                dna = d.new_empty((n, d.shape[1]))
                rna = r.new_empty((n, r.shape[1]))
            dna[sl], rna[sl] = d, r
            y[sl], groups[sl] = labels, i
            end = sl.stop
        counts = records[name]["counts"]
        require(
            end - start == records[name]["n"] == entry[1]["n"]
            and np.bincount(y[start:end], minlength=3).tolist()
            == [counts[k] for k in ("Reference", "Germline", "Somatic")]
            # Sparse source Counters omit a zero indel bin. Check both bins.
            and np.bincount(
                evidence[start:end, 0][y[start:end] == 2], minlength=2
            ).tolist()
            == [counts["somatic_snv"], counts.get("somatic_indel", 0)]
            and entry[1]["unsupported"]["Somatic"] == 0,
            "positive or class count drift",
        )
    require(
        end == n and dna.isfinite().all().item() and rna.isfinite().all().item(),
        "invalid design",
    )
    return dna, rna, y, groups, evidence


def run(root, sha, out, device):
    import torch

    from scripts import contrast_data
    from scripts import contrast_fit as fit

    require(fit.code() == CODE, "unexpected EvoSomatic version")
    plan, batch, manifest = load_development(root, sha)
    out.mkdir()
    identity = contrast_data.check_identity(batch)
    require(identity["passed"], "failed panel identity")
    identity["roster"] = manifest["selection_sha256"]
    torch.set_num_threads(int(os.environ.get("JOB_CPUS", "1")))
    torch.use_deterministic_algorithms(True)
    study = {
        "schema": "rnadnavar.nested.1",
        "dataset_sha256": sha,
        "code": CODE,
        "recipe": fit.RECIPE,
        "identity": write(out / "identity.json", encode(identity)),
        "validation": plan["valid"],
        "group_order": list(batch),
        "torch": str(torch.__version__),
        "device": device,
        "gpu": torch.cuda.get_device_name(0) if device == "cuda" else None,
        "arms": {},
    }
    dna, rna, y, groups, evidence = materialize(batch, manifest["records"], fit, device)

    def mask(names):
        return np.isin(groups, [list(batch).index(k) for k in names])

    valid = mask(plan["valid"])
    truth = y[valid] == 2
    indel, alt, dp, coverage = evidence[valid, :4].T
    strata = fit.strata(indel.astype(bool), alt, dp, coverage)
    require(
        (int(truth[strata["snv"]].sum()), int(truth[strata["indel"]].sum())) == (83, 2),
        "validation drift",
    )
    vd, vr = dna[valid].cpu(), rna[valid].cpu()
    for key in ("4", "12", "all"):
        members = plan["arms"][key]
        name = str(len(members))
        train = mask(members)
        require(
            not np.any(valid & train)
            and int(train.sum()) == sum(manifest["records"][s]["n"] for s in members),
            "split drift",
        )
        model, stages = fit.fit(dna, rna, y, groups, evidence, train)
        model.cpu()
        weights = io.BytesIO()
        torch.save(model.state_dict(), weights)
        h = write(out / (name + ".pt"), weights.getvalue())
        scores = fit.predict(model, vd, vr)
        model.load_state_dict(
            torch.load(out / (name + ".pt"), map_location="cpu", weights_only=True)
        )
        for k, actual in fit.predict(model, vd, vr).items():
            require(np.array_equal(scores[k], actual), "checkpoint mismatch")
        saved = io.BytesIO()
        np.savez(
            saved, **scores, y=y[valid], group=groups[valid], evidence=evidence[valid]
        )
        # Keep the validation ranking diagnostic. No cutoff is authorized here.
        metrics = fit.compare(scores, truth, groups[valid], strata, fit=False)
        study["arms"][name] = {
            "train": members,
            "stages": stages,
            "weights": h,
            "validation": write(out / (name + ".npz"), saved.getvalue()),
            "metrics": metrics,
        }
        print(name, stages["dna"]["eligible"], metrics["snv"], flush=True)
    require(fit.code() == CODE, "code changed")
    if device == "cuda":
        study["peak_allocated"] = torch.cuda.max_memory_allocated()
    study["adapter"] = digest(Path(__file__))
    print(write(out / "study.json", encode(study)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("sha256")
    parser.add_argument("out", type=Path)
    parser.add_argument("--device", choices=("cuda", "cpu"), default="cuda")
    args = parser.parse_args()
    run(args.root, args.sha256, args.out, args.device)
