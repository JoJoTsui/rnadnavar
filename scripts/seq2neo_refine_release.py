"""Stage a training-only Seq2Neo derivative and an independent audit ledger."""

import argparse
import json
import os
import shutil
from collections import Counter
from pathlib import Path

import polars as pl

from scripts.evosomatic_inputs import save, sha256
from scripts.seq2neo_refine import VERSION, write_partition
from scripts.seq2neo_refine_inputs import (
    AUDIT,
    AUDIT_SHA,
    TRAIN_COUNTS,
    V5,
    V5_SHA,
    checked_json,
    v5_inputs,
)
from scripts.seq2neo_refine_readback import verify_exclusions, verify_partition

SOURCES = (
    "seq2neo_refine_inputs",
    "seq2neo_refine",
    "seq2neo_refine_readback",
    "seq2neo_refine_release",
)
CHECKS = f"operations/{VERSION}_checks"
DATA = f"training/{VERSION}"


def evidence_inputs(catalog: Path, folder: Path) -> dict:
    """Bind recomputed native depths to the approved tracks and counter receipts."""
    checked_json(catalog / AUDIT / "INDEX.json", AUDIT_SHA)
    meta = json.loads((folder / "complete.json").read_text())
    if (
        meta["script"] != sha256(Path(__file__).with_name("seq2neo_refine_inputs.py"))
        or meta["source"] != V5_SHA
        or meta["audit"] != AUDIT_SHA
        or set(meta["tables"]) != {f"t{i}" for i in range(29)}
    ):
        raise ValueError("Wrong evidence producer or training roster")
    return meta["tables"]


def stage(catalog: Path, evidence: Path, destination: Path):
    index, train = v5_inputs(catalog)
    tables = evidence_inputs(catalog, evidence)
    destination.mkdir(mode=0o700)
    root = destination / DATA
    audit = destination / CHECKS
    (root / "seq2neo/train").mkdir(parents=True)
    (root / "seq2neo/withheld").mkdir()
    (audit / "ledgers").mkdir(parents=True)
    parent = catalog / V5
    capture = train["capture_bed"]
    sha256(parent / capture, index["sha256"][capture])
    shutil.copyfile(parent / capture, root / capture)
    sha256(root / capture, index["sha256"][capture])
    totals = {part: Counter() for part in ("source", "retained", "withheld")}
    receipts, samples = {}, []
    for i, old in enumerate(train["samples"]):
        tag = f"t{i}"
        table = evidence / (tag + ".parquet")
        sha256(table, tables[tag])
        frame = pl.read_parquet(table)
        if frame["tag"].unique().to_list() != [tag] or frame[
            "fold"
        ].unique().to_list() != [old["selection_fold"]]:
            raise ValueError("Evidence assigned to the wrong fold or donor")
        rel = old["truth_vcf"]
        source = parent / rel
        sha256(source, old["truth_vcf_sha256"])
        sha256(Path(str(source) + ".tbi"), old["truth_tbi_sha256"])
        unknown = f"seq2neo/withheld/{tag}.bed.gz"
        ledger = audit / "ledgers" / f"{tag}.tsv.gz"
        write_partition(source, frame, root / rel, root / unknown, ledger)
        counts = verify_partition(source, root / rel, ledger)
        verify_exclusions(ledger, root / unknown)
        if (
            counts["source"] != old["class_counts"]
            or min(counts["retained"].values()) == 0
        ):
            raise ValueError("Incomplete class or source inventory")
        receipts[tag] = dict(
            counts=counts, table_sha256=tables[tag], ledger_sha256=sha256(ledger)
        )
        for part, by_label in counts.items():
            totals[part].update(by_label)
        samples.append(
            {
                **{
                    k: old[k]
                    for k in (
                        "sample_id",
                        "alignments",
                        "source_tumor_rna",
                        "split",
                        "selection_fold",
                    )
                },
                "tag": tag,
                "modality": "dna_rna",
                "truth_vcf": rel,
                "truth_vcf_sha256": sha256(root / rel),
                "truth_tbi_sha256": sha256(root / (rel + ".tbi")),
                "withheld_bed": unknown,
                "withheld_bed_sha256": sha256(root / unknown),
                "withheld_tbi_sha256": sha256(root / (unknown + ".tbi")),
                "class_counts": counts["retained"],
                "withheld_counts": counts["withheld"],
                "source_class_counts": counts["source"],
                "source_sha256": old["truth_vcf_sha256"],
            }
        )
        print(tag, counts["retained"], flush=True)
    if totals["source"] != TRAIN_COUNTS:
        raise ValueError("Incomplete v5 partition")
    record = dict(
        version=VERSION,
        assembly=index["assembly"],
        split="train",
        capture_bed=capture,
        chromosomes=train["chromosomes"],
        use="retrospective_development",
        formal_fit_authorized=False,
        calibration="HOLD",
        class_counts=totals["retained"],
        withheld_counts=totals["withheld"],
        source_class_counts=totals["source"],
        source=f"{V5}/seq2neo/train.json",
        source_sha256=index["sha256"]["seq2neo/train.json"],
        samples=samples,
    )
    save(root / "seq2neo/train.json", record)
    digests = {
        str(f.relative_to(root)): sha256(f) for f in root.rglob("*") if f.is_file()
    }
    if len(digests) != 29 * 4 + 2:
        raise ValueError("Unexpected output inventory")
    save(
        root / "INDEX.json",
        dict(
            version=VERSION,
            assembly=index["assembly"],
            reference=index["reference"],
            reference_sha256=index["reference_sha256"],
            capture_sha256=index["capture_sha256"],
            catalog_parent=V5,
            parent_sha256=V5_SHA,
            label_audit=AUDIT,
            audit_sha256=AUDIT_SHA,
            generator_sha256={
                k + ".py": sha256(Path(__file__).with_name(k + ".py")) for k in SOURCES
            },
            checks=CHECKS,
            seq2neo={"train": "seq2neo/train.json"},
            report_only=dict(
                manifest=V5 + "/seq2neo/valid.json",
                sha256=index["sha256"]["seq2neo/valid.json"],
                fit=False,
            ),
            castle_control=dict(
                manifest=V5 + "/castle/manifest.json",
                sha256=index["sha256"]["castle/manifest.json"],
            ),
            use="retrospective_development",
            formal_fit_authorized=False,
            calibration="HOLD",
            training_roles=["train"],
            test_training_allowed=False,
            modalities=["dna_rna", "dna_only_paired_control"],
            policy={
                "labels": "Original primary Germline and Somatic only. No class changes. RNA is never required.",
                "unknown": "All omissions are unknown. Withheld BEDs block the full REF. Never infer Reference from absence.",
                "reference": "None supplied. Defer candidate discovery. Only independently reviewed exact alleles may be negatives.",
                "folds": "One donor per unit. Keep DNA and RNA views together, never as independent examples.",
                "paths": "Resolve VCF, TBI and BED under this version. Resolve parent and checks under the dataset catalog.",
            },
            statistics=totals,
            sha256=digests,
        ),
    )
    save(
        audit / "partition.json",
        dict(
            dataset_sha256=sha256(root / "INDEX.json"), samples=receipts, totals=totals
        ),
    )
    print("COMPLETE", json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog", type=Path)
    p.add_argument("evidence", type=Path)
    p.add_argument("destination", type=Path, help="Fresh private staging directory")
    args = p.parse_args()
    stage(args.catalog, args.evidence, args.destination)
