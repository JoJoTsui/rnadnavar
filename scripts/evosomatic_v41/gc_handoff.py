"""Bind six caller VCFs, three mapped BAMs and one realigned rescue per GC pilot donor."""

import argparse
import csv
import io
import json
import os
import re
from pathlib import Path

from gc_inputs import ROSTER, pilot
from gc_panel import PANEL, REFERENCE, SUFFIX, mapped
from release import DATASET
from selection import ROOT, checked_copy, digest, encode, read_checked, require, write

CALLERS = ("deepsomatic", "mutect2", "strelka")


def sources(base, sample):
    normal = sample + "DN"
    dna = f"{sample}DT_vs_{normal}"
    rna = f"{sample}RT_realign_vs_{normal}"
    rescue = f"{dna}_rescued_{rna}"
    row = {"sample_id": sample, "base_output_dir": str(base)}
    for assay, suffix in SUFFIX.items():
        row["bam_" + suffix.lower()] = str(mapped(base, sample, assay))
    for modality, prefix, pair in [
        ("dna", base, dna),
        ("rna", base / "vcf_realignment", rna),
    ]:
        for caller in CALLERS:
            row[f"caller_{modality}_{caller}"] = str(
                prefix
                / "normalized"
                / caller
                / pair
                / f"{pair}.{caller}.variants.dec.norm.vcf.gz"
            )
    row["rescue_vcf_path"] = str(
        base
        / "vcf_realignment/rescue"
        / rescue
        / f"{rescue}.filtered.vcf.stripped.vcf.gz"
    )
    return row


def checked_rows(base, people, report):
    require(
        report["scope"] == "matched_triplet"
        and report["roster"] == ROSTER
        and report["passed"] is True
        and report["control_identity"] is True
        and report["base"] == DATASET
        and report["controls"] == 36
        and report["reference"] == REFERENCE
        and report["panel"] == PANEL
        and set(report["checks"]) == set(people) == {"GC01", "GC02"},
        "unverified triplets",
    )
    rows = []
    paths = set()
    for sample in people:
        checks = report["checks"][sample]
        require(
            set(checks) == {"tumor", "rna", "original_normal"}
            and all(
                v["matched"] is True and v["comparisons"] == 37 for v in checks.values()
            ),
            "incomplete match",
        )
        row = sources(base, sample)
        for field, value in row.items():
            if field in ("base_output_dir", "sample_id"):
                continue
            path = Path(value).resolve(strict=True)
            require(
                path.is_relative_to(base.resolve())
                and path.is_file()
                and path.stat().st_size > 0
                and path not in paths,
                "missing, reused or external source",
            )
            paths.add(path)
        for assay, suffix in SUFFIX.items():
            require(
                digest(Path(row["bam_" + suffix.lower()]))
                == report["files"][sample]["sources"][assay],
                "alignment changed after panel",
            )
        rows.append(row)
    return rows


def collect(root, trace, dest):
    """Bind both RNA rounds to task originals, published VCFs and rejected rows."""
    outputs = root / "isolate/output"
    require(
        trace.resolve().parent == (outputs / "pipeline_info").resolve(),
        "trace outside pilot",
    )
    expected = {}
    for s in ("GC01", "GC02"):
        for suffix, directory in (
            ("", outputs),
            ("_realign", outputs / "vcf_realignment"),
        ):
            pair = f"{s}RT{suffix}_vs_{s}DN"
            name = pair + ".deepsomatic.variants.dec.norm.vcf.gz"
            expected[name] = directory / "normalized/deepsomatic" / pair / name
    reports = {}
    dest.mkdir()
    with trace.open() as f:
        for task in csv.DictReader(f, delimiter="\t"):
            if ":BCFTOOLS_NORM (" not in task["name"]:
                continue
            token = task["hash"]
            require(
                re.fullmatch(r"[0-9a-f]{2}/[0-9a-f]{6}", token)
                and task["status"] in ("COMPLETED", "CACHED"),
                "invalid normalization task",
            )
            (folder,) = (root / "work").glob(token + "*")
            for receipt in folder.glob("*.quarantine.json"):
                report = json.loads(receipt.read_bytes())
                source = receipt.name.removesuffix(".quarantine.json") + ".gz"
                require(
                    source in expected and source not in reports, "unexpected RNA task"
                )
                require(
                    digest(expected[source]) == report["retained"],
                    "changed published VCF",
                )
                require(
                    digest(folder / "source" / source) == report["source"],
                    "changed pre-quarantine VCF",
                )
                rows = receipt.with_suffix(".tsv")
                checked_copy(rows, dest / rows.name, report["excluded"])
                reports[source] = {**report, "task": token, "rows": rows.name}
    require(reports.keys() == expected.keys(), "missing RNA quarantine")
    return reports


def handoff(args):
    people = pilot(args.roster)
    report = json.loads(read_checked(args.identity, args.pin))
    require(digest(args.reference) == REFERENCE, "wrong reference")
    rows = checked_rows(args.root / "isolate/output", people, report)
    stream = io.StringIO()
    writer = csv.DictWriter(
        stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)
    args.out.mkdir()
    quarantined = collect(args.root, args.trace, args.out / "quarantine")
    manifest = args.out / "inputs.tsv"
    key = write(manifest, stream.getvalue().encode())
    settings = json.loads(
        (
            ROOT / "examples/seq2neo/config/separated_three_class_v2_cohort.json"
        ).read_bytes()
    )
    require(
        settings["policy"] == "separated_three_class_v2"
        and settings["candidate_only"] is True,
        "candidate-only policy",
    )
    workers = min(
        len(rows),
        int(os.environ["JOB_CPUS"]),
        (int(os.environ["JOB_GIB"]) - settings["reserve_memory_gib"])
        // settings["memory_gib_per_worker"],
    )
    require(workers > 0, "need memory for at least one candidate worker")
    settings.update(
        expected_samples=2,
        pilot_samples=list(people),
        workers=workers,
        fasta=str(args.reference),
        manifest=str(manifest),
        work_root=str(args.out / "scratch"),
        output_root=str(args.out / "primary"),
    )
    config = write(args.out / "pilot.json", encode(settings))
    print(
        write(
            args.out / "handoff.json",
            encode(
                {
                    "roster": ROSTER,
                    "identity": args.pin,
                    "reference": REFERENCE,
                    "fit_allowed": False,
                    "inputs": key,
                    "config": config,
                    "trace": digest(args.trace),
                    "quarantine": quarantined,
                }
            ),
        ),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("roster", "reference", "root", "identity", "trace", "out"):
        parser.add_argument("--" + k, type=Path, required=True)
    parser.add_argument("--pin", required=True)
    handoff(parser.parse_args())
