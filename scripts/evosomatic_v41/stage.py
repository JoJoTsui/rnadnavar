"""Stage verified v4 feature parts with relative receipt paths and fixed experimental arms."""

import argparse
import json
import zipfile
from collections import Counter
from pathlib import Path

from selection import (
    CHROMS,
    arguments,
    checked_copy,
    derive,
    encode,
    read_checked,
    require,
    snapshot,
    write,
)


def members(plan):
    return {
        "train": plan["arms"]["all"],
        "valid": plan["valid"],
        "test": plan["test"],
        "benchmark": ["WES_LL", "HG008"],
    }


def verify_receipt(s, role, receipt):
    expected = "public" if role == "benchmark" else role
    require(
        receipt["schema"] == "contrast.parts.2"
        and receipt["sample"] == s
        and receipt["role"] == expected,
        "unexpected sample or role",
    )
    numbers = (
        ([20] if s == "HG008" else list(range(1, 23)))
        if role == "benchmark"
        else CHROMS[role]
    )
    chroms = [f"chr{i}" for i in numbers]
    require(
        receipt["chromosomes"] == chroms
        and [(p["chrom"], p["file"]) for p in receipt["parts"]]
        == [(c, c + ".npz") for c in chroms],
        "incomplete chromosome coverage",
    )
    require(
        sum(p["n"] for p in receipt["parts"]) == receipt["n"] > 0, "invalid part counts"
    )
    require(
        set(receipt["files"])
        == ({"normal", "tumor"} if s == "HG008" else {"normal", "tumor", "rna"}),
        "wrong assays",
    )
    require(
        (receipt["unsupported"] is None) == (role in ("test", "benchmark")),
        "incorrect supervision",
    )


def stage(args):
    archive = args.archive
    plan = derive(args.data, args.evo, args.pilot, archive)
    sums = snapshot(archive)

    def load(rel):
        return json.loads(read_checked(archive / rel, sums[rel]))

    dev = load("development/manifest.json")
    retrospective = load("retrospective/manifest.json")
    public = load("public.json")
    original = load("INDEX.json")
    require(
        not retrospective["training_allowed"]
        and not retrospective["calibration_allowed"]
        and not retrospective["test_labels_read"],
        "test exposure",
    )
    out = args.out
    out.mkdir()
    checks = out / "audit"
    checks.mkdir()
    for rel in (
        "development/screen.json",
        "development/identity.json",
        "cross_identity.json",
        "g7.audit.json",
        "discovery.json",
        "review_manifest.json",
        "headers.json",
    ):
        checked_copy(archive / rel, checks / Path(rel).name, sums[rel])
    # The review list stays outside the feature tree. No ambiguous target is materialized.
    checked_copy(
        archive / "review_only.jsonl",
        checks / "review_only.jsonl",
        sums["review_only.jsonl"],
    )
    require(
        load("review_manifest.json")["training_input"] is None,
        "unexpected negative export",
    )
    roster = write(out / "selection.json", encode(plan))
    records = {}
    libraries = set()
    totals = {}
    for role, ids in members(plan).items():
        labels = Counter()
        n = 0
        commands = []
        for s in ids:
            require(s not in records, "overlapping roles")
            if role in ("train", "valid"):
                item = dev["roles"][role]["members"][s]
                f, h = Path(item["receipt"]), item["sha256"]
                labels.update(item["counts"])
            elif role == "test":
                f, h = (
                    archive / "parts" / s / "receipt.json",
                    retrospective["subjects"][s]["receipt_sha256"],
                )
            else:
                bench = public["cohorts"][s]
                f, h = Path(bench["receipt"]), bench["sha256"]
            receipt = json.loads(read_checked(f, h))
            verify_receipt(s, role, receipt)
            require(
                receipt["native"] == dev["native"]
                and receipt["producer"] == dev["producer"],
                "inconsistent producer",
            )
            hashes = set(receipt["files"].values())
            require(
                len(hashes) == len(receipt["files"]) and hashes.isdisjoint(libraries),
                "reused library",
            )
            libraries.update(hashes)
            directory = out / "features" / s
            directory.mkdir(parents=True)
            checked_copy(f, directory / f.name, h)
            for part in receipt["parts"]:
                dst = directory / part["file"]
                checked_copy(f.parent / part["file"], dst, part["sha256"])
                fields = set(receipt["files"]) | {"sites"}
                if role in ("train", "valid"):
                    fields.add("label")
                with zipfile.ZipFile(dst) as z:
                    require(
                        sorted(z.namelist()) == sorted(k + ".npy" for k in fields),
                        "wrong NPZ roles",
                    )
            if role != "benchmark":
                panel = receipt["panel"]
                require(
                    panel["file"] == "panel.npz" and panel["n"] == 10850,
                    "identity panel",
                )
                checked_copy(
                    f.parent / panel["file"], directory / panel["file"], panel["sha256"]
                )
            rec = {
                "role": role,
                "n": receipt["n"],
                "path": f"features/{s}/receipt.json",
                "sha256": h,
            }
            if role in ("train", "valid"):
                require(item["n"] == receipt["n"], "label count drift")
                rec.update(
                    {k: item[k] for k in ("counts", "labels_sha256", "unsupported")}
                )
            records[s] = rec
            n += receipt["n"]
            commands.append(f"{h}  {rec['path']}\n")
        totals[role] = {"donors": len(ids), "records": n, "labels": labels or None}
        write(out / (role + ".receipts"), "".join(commands).encode())
    for role in ("train", "valid"):
        require(
            totals[role]["labels"] == dev["roles"][role]["counts"]
            and totals[role]["records"] == dev["roles"][role]["n"],
            "incomplete development role",
        )
    manifest = {
        "schema": "rnadnavar.dataset_v4_1.1",
        "selection_sha256": roster,
        "assembly": "GRCh38",
        "purpose": "retrospective_development",
        "training_roles": ["train"],
        "calibration": "HOLD",
        "reserved_groups": 13,
        "hard_negative_input": None,
        "records": records,
        "totals": totals,
        "producer": dev["producer"],
        "native": dev["native"],
        "source_index_sha256": sums["INDEX.json"],
        "supplementary_filter": original["g7_chr2_20_accepted_train"],
    }
    print("dataset", write(out / "dataset.json", encode(manifest)), totals, flush=True)


def load_development(root, h):
    """No test or benchmark feature is opened on the fit path."""
    m = json.loads(read_checked(root / "dataset.json", h))
    plan = json.loads(read_checked(root / "selection.json", m["selection_sha256"]))
    require(
        m["schema"] == "rnadnavar.dataset_v4_1.1"
        and m["training_roles"] == ["train"]
        and m["hard_negative_input"] is None
        and plan["development_only"],
        "unexpected training inputs",
    )
    split = members(plan)
    require(
        sum(map(len, split.values())) == len(m["records"])
        and {s: r for r, group in split.items() for s in group}
        == {s: v["role"] for s, v in m["records"].items()},
        "role conflict",
    )
    require(
        plan["arms"]["4"] == split["train"][:4]
        and plan["arms"]["12"] == split["train"][:12]
        and [len(split[r]) for r in ("train", "valid", "test")] == [29, 7, 2],
        "arm drift",
    )
    batch = {}
    for role in ("train", "valid"):
        for s in split[role]:
            entry = m["records"][s]
            require(
                entry["path"] == f"features/{s}/receipt.json", "unexpected location"
            )
            f = root / entry["path"]
            row = json.loads(read_checked(f, entry["sha256"]))
            verify_receipt(s, role, row)
            require(
                row["producer"] == m["producer"] and row["native"] == m["native"],
                "feature construction drift",
            )
            batch[s] = (f.parent, row, entry["sha256"])
    return plan, batch, m


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    arguments(parser)
    stage(parser.parse_args())
