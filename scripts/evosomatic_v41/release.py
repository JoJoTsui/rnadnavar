"""Assemble the private release. Promote only after a second worker verifies the inventory."""

import argparse
import json
from pathlib import Path

from selection import (
    checked_copy,
    digest,
    encode,
    read_checked,
    require,
    snapshot,
    write,
)
from stage import load_development

DATASET = "a05c1c6969182a2a3dafe6a692f58de64025af8cca146fb74ebae2eae27b0659"


def verify_coverage(root):
    plan, _, m = load_development(root, DATASET)
    expected = {}
    for record in m["records"].values():
        f = root / record["path"]
        receipt = json.loads(read_checked(f, record["sha256"]))
        expected[f] = record["sha256"]
        parts = receipt["parts"] + (
            [receipt["panel"]] if record["role"] != "benchmark" else []
        )
        for part in parts:
            expected[f.parent / part["file"]] = part["sha256"]
    b = root / "benchmarks"
    src = json.loads(
        read_checked(
            b / "sources.json",
            "bf7d09d91e67b64b733d3c84baeeba2a19d6df7c8de643c756305d0823d208c5",
        )
    )
    truth = json.loads(
        read_checked(
            b / "truth.json",
            "4c83253350fde926a620dea710c64c07f704a51582ce989ebe3aae693c08c0a0",
        )
    )
    chr20 = b / "HG008/chr20"
    views = json.loads((chr20 / "views.json").read_bytes())
    for version, entry in truth["hg008"].items():
        for mask, counts in entry["chr20"].items():
            stem = f"v{version}.{mask}"
            view = views[stem]
            require(
                view["bases"] == counts["bases"]
                and view["records"] == counts["records"],
                "wrong chr20 view",
            )
            for ext in ("bed", "vcf.gz", "vcf.gz.tbi"):
                expected[chr20 / (stem + "." + ext)] = view[ext]
    require(
        set(truth["hg008"]) == {"0.3", "0.4"}
        and truth["seqc2"]["mask"]["bases"] == 79850333,
        "incomplete benchmark audit",
    )
    for k, folder in [("HG008", "HG008"), ("WES_LL", "SEQC2")]:
        for name, h in src[k].items():
            expected[b / folder / name] = h
    p = b / "publisher"
    for line in (
        read_checked(p / "SHA256SUMS", src["publisher_inventory"]).decode().splitlines()
    ):
        h, path = line.split("  ", 1)
        expected[p / path] = h
    parity = json.loads((root / "audit/gate_parity.json").read_bytes())
    require(
        parity["roster"] == m["selection_sha256"]
        and parity["arm"] == "all"
        and len(parity["outputs"]) == 58
        and len(parity["runs"]) == 10
        and all((x["kept"], x["dropped"]) == (699738, 263387) for x in parity["runs"]),
        "gate drift",
    )
    stability = json.loads((root / "development/stability.json").read_bytes())
    study = json.loads(
        read_checked(root / "development/study.json", stability["study_sha256"])
    )
    require(
        study["dataset_sha256"] == DATASET
        and study["validation"] == plan["valid"]
        and set(study["arms"]) == {"4", "12", "29"},
        "wrong experiment",
    )
    expected[root / "development/identity.json"] = study["identity"]
    expected[root / "reproduction/release/train.py"] = study["adapter"]
    for k, r in study["arms"].items():
        require(r["train"] == plan["arms"]["all" if k == "29" else k], "wrong arm")
        expected[root / f"development/{k}.pt"] = r["weights"]
        expected[root / f"development/{k}.npz"] = r["validation"]
    return expected


def inventory(root):
    expected = verify_coverage(root)
    files = {}
    for f in sorted(root.rglob("*")):
        require(not f.is_symlink(), "link in release")
        if f.is_dir() or f == root / "SHA256SUMS":
            continue
        h = digest(f)
        require(
            f.stat().st_size > 0 and expected.pop(f, h) == h, f"unverified content {f}"
        )
        if (
            f.suffix in (".json", ".tsv", ".md", ".py", ".sh", ".receipts")
            or f.name == "SHA256SUMS"
        ):
            require(b"\x00" not in f.read_bytes(), f"NUL metadata {f}")
        files[f.relative_to(root).as_posix()] = h
    require(not expected, "missing authenticated files")
    return "".join(f"{h}  {name}\n" for name, h in files.items()).encode()


def build(work, archive, root, bcm_pattern):
    require(
        {x.name for x in root.iterdir()} == {"benchmarks"},
        "need a fresh benchmark-only directory",
    )
    sums = snapshot(archive)

    def copy(src, name, h=None):
        dst = root / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        checked_copy(src, dst, h or digest(src))

    read_checked(work / "bundle/dataset.json", DATASET)
    for dirname, destination in [("bundle", ""), ("fits", "development")]:
        source = work / dirname
        for f in sorted(source.rglob("*")):
            if f.is_file() and f.name != "review_only.jsonl":
                copy(f, Path(destination) / f.relative_to(source))
    for rel, h in sums.items():
        if rel.endswith((".py", ".sh")) or rel == "PROTOCOL.md":
            copy(archive / rel, Path("reproduction/extraction") / rel, h)
    for assay in ("tumor", "normal"):
        folder = work / "jobs" / bcm_pattern.format(assay)
        require((folder / "done").is_file(), "incomplete source check")
        for suffix in (
            "md5",
            "sha256",
            "source.count",
            "slice.count",
            "original.sam.sha256",
            "slice.sam.sha256",
        ):
            f = folder / f"{assay}.{suffix}"
            copy(f, Path("benchmarks/BCM") / f.name)
        for a, b in [
            ("original.sam.sha256", "slice.sam.sha256"),
            ("source.count", "slice.count"),
        ]:
            left = (folder / f"{assay}.{a}").read_bytes()
            require(
                left and left == (folder / f"{assay}.{b}").read_bytes(),
                "incomplete BCM verification",
            )
    copy(work / "gate/parity.json", "audit/gate_parity.json")
    src = Path(__file__).resolve().parent
    for f in src.iterdir():
        if f.suffix in {".py", ".sh"}:
            copy(f, Path("reproduction/release") / f.name)
    copy(src.parents[1] / "docs/EVOSOMATIC_V41.md", "README.md")
    index = {
        "schema": "rnadnavar.v4.1.release.1",
        "dataset": "dataset.json",
        "sha256": DATASET,
        "selection": "selection.json",
        "benchmark_inputs": "benchmarks/sources.json",
        "truth": "benchmarks/truth.json",
        "validation_study": "development/study.json",
        "scope": "private_retrospective_development",
        "training_roles": ["train"],
        "calibration": "HOLD",
        "confirmation_groups_sealed": 13,
        "benchmark_policy": {
            "SEQC2": "WES_LL v1.2.1 publisher_pass + scoring.bed",
            "HG008": "BCM chr20 DNA only. Frozen v0.3 nogermlineinterference. Separate v0.4 all.",
        },
    }
    write(root / "INDEX.json", encode(index))
    data = inventory(root)
    print(write(root / "SHA256SUMS", data), len(data.splitlines()), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--bcm-pattern", default="v41-bcm-{}-1212")
    parser.add_argument("--verify", metavar="SHA256")
    args = parser.parse_args()
    if args.verify:
        lines = read_checked(args.root / "SHA256SUMS", args.verify)
        require(inventory(args.root) == lines, "inventory drift")
        print("Verified", len(lines.splitlines()), args.verify, flush=True)
    else:
        require(args.work and args.archive, "need --work and --archive")
        build(args.work, args.archive, args.root, args.bcm_pattern)
