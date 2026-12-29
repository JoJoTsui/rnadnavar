"""Read back indexed v3 labels and prove both releases extend the frozen v2 partition."""

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

from scripts.evosomatic_inputs import sha256
from scripts.seq2neo_refine_inputs import TRAIN_COUNTS, V5, checked_json, v5_inputs
from scripts.seq2neo_refine_readback import verify_partition
from scripts.seq2neo_repeat_guard import CHECKS as V2_CHECKS
from scripts.seq2neo_repeat_guard import verify_masks
from scripts.seq2neo_v3 import PROTOCOL_SHA
from scripts.seq2neo_v3_release import CHECKS, DATA, MANIFESTS, VERSION, evidence_index
from scripts.verify_seq2neo_refinement import GUARDED_PARTITION_SHA, GUARDED_SHA

TIER_CLASSES = {
    "DNA_SINGLE": "S",
    "DNA_SOMATIC": "S",
    "RNA_SOMATIC": "S",
    "DNA_GERMLINE": "G",
    "RNA_GERMLINE": "G",
}


def transitions(prior: Path, shared: Path, assisted: Path, decisions: Path) -> Counter:
    """Align by the donor's exact allele order, class and repeat endpoint."""
    tally = Counter()
    with (
        gzip.open(prior, "rt") as old,
        gzip.open(shared, "rt") as dna,
        gzip.open(assisted, "rt") as mixed,
        gzip.open(decisions, "rt") as evidence,
    ):
        rows = [
            csv.reader(stream, delimiter="\t") for stream in (old, dna, mixed, evidence)
        ]
        heads = [next(it) for it in rows]
        if (
            heads[0] != heads[1]
            or heads[0] != heads[2]
            or heads[3] != ["row", "tier", "first_stop"]
        ):
            raise ValueError("Unexpected transition ledger")
        for i, (v2, x, y, (row, tier, stop)) in enumerate(zip(*rows, strict=True)):
            if any(r[:5] != v2[:5] or r[7] != v2[7] for r in (x, y)) or int(row) != i:
                raise ValueError("Inconsistent allele order or span")
            if tier not in ("V2", "HOLD") and TIER_CLASSES.get(tier) != v2[4]:
                raise ValueError("Unexpected tier or class")
            if (v2[5] == "KEEP") != (tier == "V2") or (tier == "HOLD") != (stop != "."):
                raise ValueError("Unexpected v2 membership or disposition")
            common = (
                "HOLD" if tier in ("HOLD", "RNA_GERMLINE", "RNA_SOMATIC") else "KEEP"
            )
            extra = "HOLD" if tier == "HOLD" else "KEEP"
            if x[5:] != [
                common,
                "RNA_DEPENDENT" if common != extra else stop,
                v2[7],
            ] or y[5:] != [extra, stop, v2[7]]:
                raise ValueError("Wrong arm for a donor allele")
            tally[tier] += 1
    return tally


def verify(
    catalog: Path, root: Path, audit: Path, dataset_sha256: str, partition_sha256: str
) -> dict:
    idx = checked_json(root / "INDEX.json", dataset_sha256)
    part = checked_json(audit / "partition.json", partition_sha256)
    baseline = checked_json(
        catalog / V2_CHECKS / "partition.json", GUARDED_PARTITION_SHA
    )
    parent, train = v5_inputs(catalog)
    if (
        idx["version"] != VERSION
        or idx["formal_fit_authorized"]
        or idx["test_training_allowed"]
        or idx["training_roles"] != ["train"]
        or idx["calibration"] != "HOLD"
        or idx["protocol_sha256"] != PROTOCOL_SHA
        or idx["comparison_sha256"] != GUARDED_SHA
        or part["dataset_sha256"] != dataset_sha256
        or part["previous_partition_sha256"] != GUARDED_PARTITION_SHA
    ):
        raise ValueError("Wrong release, training scope or parent")
    sha256(audit / "PROTOCOL.md", PROTOCOL_SHA)
    evidence_index(audit / "evidence", idx["evidence_sha256"])
    paths = {str(f.relative_to(root)) for f in root.rglob("*") if f.is_file()}
    if paths != set(idx["sha256"]) | {"INDEX.json"} or len(paths) != 294:
        raise ValueError("Wrong v3 inventory")
    for file, pin in idx["sha256"].items():
        sha256(root / file, pin)
    docs = {}
    totals = {}
    for arm, rel in MANIFESTS.items():
        doc = json.loads((root / rel).read_bytes())
        if (
            doc["version"] != VERSION
            or doc["arm"] != arm
            or doc["split"] != "train"
            or doc["requires_rna_selection"] != (arm == "rna_assisted")
            or doc["formal_fit_authorized"]
            or doc["calibration"] != "HOLD"
            or doc["chromosomes"] != train["chromosomes"]
            or len(doc["samples"]) != 29
        ):
            raise ValueError("Wrong training manifest")
        docs[arm] = doc
        totals[arm] = {k: Counter() for k in ("source", "retained", "withheld")}
    tiers = Counter()
    for i, old in enumerate(train["samples"]):
        tag = f"t{i}"
        receipt = part["samples"][tag]
        prior = catalog / V2_CHECKS / f"ledgers/{tag}.tsv.gz"
        sha256(prior, baseline["samples"][tag]["ledger_sha256"])
        source = catalog / V5 / old["truth_vcf"]
        sha256(source, parent["sha256"][old["truth_vcf"]])
        sha256(Path(f"{source}.tbi"), old["truth_tbi_sha256"])
        decisions = audit / f"decisions/{tag}.tsv.gz"
        sha256(decisions, receipt["decisions_sha256"])
        logs = {arm: audit / f"ledgers/{arm}/{tag}.tsv.gz" for arm in MANIFESTS}
        for arm, ledger in logs.items():
            s = docs[arm]["samples"][i]
            item = receipt[arm]
            sha256(ledger, item["ledger_sha256"])
            if (
                s["tag"] != tag
                or s["source_sha256"] != old["truth_vcf_sha256"]
                or any(
                    s[k] != old[k]
                    for k in ("sample_id", "alignments", "selection_fold", "split")
                )
            ):
                raise ValueError("Different donor, fold or libraries")
            for path_key, prefix in (
                ("truth_vcf", "truth"),
                ("withheld_bed", "withheld"),
                ("reference_exclusion_bed", "reference_exclusion"),
            ):
                rel = s[path_key]
                if (
                    idx["sha256"][rel] != s[path_key + "_sha256"]
                    or idx["sha256"][rel + ".tbi"] != s[prefix + "_tbi_sha256"]
                ):
                    raise ValueError("Manifest path or digest mismatch")
            counts = verify_partition(source, root / s["truth_vcf"], ledger)
            bases, protected = verify_masks(
                ledger, root / s["withheld_bed"], root / s["reference_exclusion_bed"]
            )
            if (
                counts != item["counts"]
                or counts["retained"] != s["class_counts"]
                or counts["withheld"] != s["withheld_counts"]
                or (bases, protected) != (item["held_bases"], item["protected_bases"])
                or protected != baseline["samples"][tag]["protected_bases"]
            ):
                raise ValueError("Inconsistent masks or class counts")
            for key, val in counts.items():
                totals[arm][key].update(val)
        t = transitions(prior, logs["shared"], logs["rna_assisted"], decisions)
        if t != receipt["tiers"]:
            raise ValueError("Inconsistent tier counts")
        tiers.update(t)
    for arm, stats in totals.items():
        slot = "statistics" if arm == "shared" else "rna_assisted_statistics"
        if (
            stats["source"] != TRAIN_COUNTS
            or stats != part["totals"][arm]
            or stats != idx[slot]
            or stats["retained"] != docs[arm]["class_counts"]
            or stats["withheld"] != docs[arm]["withheld_counts"]
        ):
            raise ValueError("Inconsistent totals")
    return {
        "files": len(paths),
        "donors": len(train["samples"]),
        "tiers": tiers,
        "counts": totals,
        "index": dataset_sha256,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("dataset_sha256")
    parser.add_argument("partition_sha256")
    parser.add_argument("--stage", type=Path)
    args = parser.parse_args()
    base = args.stage or args.catalog
    print(
        json.dumps(
            verify(
                args.catalog,
                base / DATA,
                base / CHECKS,
                args.dataset_sha256,
                args.partition_sha256,
            ),
            sort_keys=True,
        )
    )
