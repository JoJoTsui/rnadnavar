"""Screen the two GC donors against the 36 frozen development controls on chr2."""

import argparse
import io
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pysam
from gc_inputs import ROSTER
from release import DATASET
from selection import digest, encode, read_checked, require, write
from stage import load_development

PANEL = "81c59e13ce3f098cad48416e3b564723d2342983b3d0f6f777e3f89afe82b9b5"
NATIVE = "8c43dd03a936ad9065f69b17ece4885ffdb8db90b2f665f37abad88b5803630f"
REFERENCE = "93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564"
SUFFIX = {"normal": "DN", "tumor": "DT", "rna": "RT"}


def mapped(root, sample, assay):
    name = sample + SUFFIX[assay]
    suffix = ".bam" if assay == "rna" else ".sorted.bam"
    return root / "preprocessing/mapped" / name / (name + suffix)


def check_original(data, original, matrix, samples):
    previous = json.loads((original / "identity.json").read_bytes())
    require(
        previous["passed"] is True
        and previous["scope"] == "dna_only"
        and previous["roster"] == ROSTER
        and previous["panel"] == PANEL
        and previous["reference"] == REFERENCE
        and previous["base"] == DATASET,
        "invalid processed WES screen",
    )
    controls = matrix[: -len(samples)]
    for s, profile in zip(samples, matrix[-len(samples) :], strict=True):
        blob = read_checked(original / (s + ".npz"), previous["files"][s]["panel"])
        with np.load(io.BytesIO(blob), allow_pickle=False) as archived:
            controls.append(
                {
                    "normal": archived["normal"],
                    "tumor": profile["normal"],
                    "rna": profile["rna"],
                }
            )
    # Compare newly mapped normals to the archival normals, using the same
    # DNA depth floor as the tumor comparison. The panel is symmetric for DNA.
    return {
        s: row["tumor"]
        for s, row in zip(
            samples, data.compare_panel(controls)[-len(samples) :], strict=True
        )
    }


def screen(args):
    from scripts import contrast_data as data
    from scripts import contrast_extract as extract

    require(
        digest(Path(data.__file__))
        == "e3685c33313c6c20d627a6973997bf752347fa2e0a858670d42e5fdca8978ed8"
        and digest(Path(extract.__file__))
        == "84a4fb5216eeffbaaf752ba65022703b26c76147ddb41aa1f11533b10d6bfc06",
        "wrong identity code",
    )
    plan = json.loads(read_checked(args.roster, ROSTER))
    require(
        digest(args.native) == NATIVE
        and digest(args.panel) == PANEL
        and digest(args.reference) == REFERENCE,
        "producer or reference drift",
    )
    _, batch, _ = load_development(args.base, DATASET)
    matrix = []
    for src, row, _ in batch.values():
        require(row["panel"]["source"] == PANEL, "incompatible reference panel")
        matrix.append(data.load_part(src, row["panel"]))
    n = len(matrix)
    out = args.out
    out.mkdir()
    samples = {
        f"GC{i:02d}": patient
        for i, patient in enumerate(plan["allocation"]["pilot"], 1)
    }
    sources = {}
    if args.rna_screen:
        original = args.rna_screen / "dna-check"
        dna = json.loads((original / "identity.json").read_bytes())
        require(
            dna["roster"] == ROSTER
            and dna["passed"] is True
            and dna["scope"] == "dna_only"
            and dna["panel"] == PANEL
            and dna["reference"] == REFERENCE,
            "DNA screen mismatch",
        )
        for sample in samples:
            sources[sample, "rna"] = (
                out.parent / (sample + "RT.chr2.bam"),
                sample + "RT",
            )
    elif args.processed_wes:
        for sample, patient in samples.items():
            for assay, t in (("normal", "N"), ("tumor", "T")):
                sources[sample, assay] = (
                    args.processed_wes / (patient + t + ".sorted.markdup.BQSR.bam"),
                    patient + t,
                )
    else:
        for sample in samples:
            for assay, suffix in SUFFIX.items():
                sources[sample, assay] = (
                    mapped(args.aligned / "output", sample, assay),
                    sample + suffix,
                )
    require(
        len({p.resolve() for p, _ in sources.values()}) == len(sources),
        "repeated alignment",
    )

    def count(key):
        path, sm = sources[key]
        with pysam.AlignmentFile(
            str(path), reference_filename=str(args.reference)
        ) as b:
            require(
                b.has_index() and b.get_reference_length("chr2") == 242193529,
                "index or build mismatch",
            )
            require(
                {r["SM"] for r in b.header.to_dict()["RG"]} == {sm},
                "read-group mismatch",
            )
        target = out / (".".join(key) + ".counts")
        subprocess.run(
            [args.native, "count", args.reference, path, "chr2", args.panel, target],
            check=True,
        )
        return digest(path), extract.read_counts(target, 10850)[:, :4]

    with ThreadPoolExecutor(min(int(os.environ["JOB_CPUS"]), 4)) as pool:
        results = dict(zip(sources, pool.map(count, sources), strict=True))
    inputs = {}
    for s in samples:
        profiles = {key: arr for (t, key), (_, arr) in results.items() if t == s}
        hashes = {key: h for (t, key), (h, _) in results.items() if t == s}
        if args.rna_screen:
            blob = read_checked(original / (s + ".npz"), dna["files"][s]["panel"])
            with np.load(io.BytesIO(blob), allow_pickle=False) as prior:
                for key in ("tumor", "normal"):
                    profiles[key] = prior[key]
                    hashes[key] = dna["files"][s]["sources"][key]
        f = io.BytesIO()
        np.savez(f, **profiles)
        inputs[s] = {
            "panel": write(out / (s + ".npz"), f.getvalue()),
            "sources": hashes,
        }
        # compare_panel requires this array. Mark every missing RNA site
        # uncallable for the preliminary check and never export it.
        if args.processed_wes:
            profiles["rna"] = np.zeros_like(profiles["normal"])
        matrix.append(profiles)
    outcomes = data.compare_panel(matrix)
    checks = dict(zip(samples, outcomes[n:], strict=True))
    if args.processed_wes:
        for values in checks.values():
            del values["rna"]
    elif args.aligned:
        for s, result in check_original(
            data, args.aligned / "dna-check", matrix, samples
        ).items():
            checks[s]["original_normal"] = result
    passed = all(item["matched"] for s in checks.values() for item in s.values())
    controls = all(k["matched"] for pair in outcomes[:n] for k in pair.values())
    report = {
        "schema": "gc.pairing.1",
        "roster": ROSTER,
        "controls": n,
        "control_identity": controls,
        "reference": REFERENCE,
        "native": NATIVE,
        "panel": PANEL,
        "base": DATASET,
        "checks": checks,
        "files": inputs,
        "scope": "dna_only"
        if args.processed_wes
        else ("rna_screen" if args.rna_screen else "matched_triplet"),
        "fit_allowed": False,
        "passed": passed and controls,
    }
    print(
        write(out / "identity.json", encode(report)),
        report["scope"],
        report["passed"],
        flush=True,
    )
    require(report["passed"], "identity quarantine")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for item in ("roster", "reference", "native", "panel", "base", "out"):
        parser.add_argument("--" + item, type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--processed-wes", type=Path)
    group.add_argument(
        "--rna-screen", type=Path, help="DNA check root for an RNA prefix screen only"
    )
    group.add_argument(
        "--aligned", type=Path, help="private root containing output/ and dna-check/"
    )
    screen(parser.parse_args())
