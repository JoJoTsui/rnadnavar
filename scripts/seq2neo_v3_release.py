"""Write sibling shared and RNA-assisted VCFs from the same ordered v5 records."""

import argparse
import gzip
import os
import shutil
from collections import Counter
from pathlib import Path

import polars as pl
import pysam

from scripts.evosomatic_inputs import FAI_SHA, FASTA_SHA, save, sha256
from scripts.seq2neo_guard_release import capture_intervals
from scripts.seq2neo_refine_inputs import (
    AUDIT_SHA,
    TRAIN_COUNTS,
    V5,
    checked_json,
    labeled_rows,
)
from scripts.seq2neo_refine_readback import LEDGER_COLUMNS, verify_partition
from scripts.seq2neo_repeat_guard import CHECKS as V2_CHECKS
from scripts.seq2neo_repeat_guard import DATA as V2_DATA
from scripts.seq2neo_repeat_guard import (
    disposition,
    repeat_end,
    verify_masks,
    write_mask,
)
from scripts.seq2neo_v3 import PROTOCOL_SHA, select
from scripts.verify_seq2neo_refinement import (
    GUARDED_PARTITION_SHA,
    GUARDED_SHA,
    verify_release,
)

VERSION = "seq2neo-mixed-hq-v3"
DATA = f"training/{VERSION}"
CHECKS = f"operations/{VERSION}_checks"
MANIFESTS = {
    "shared": "seq2neo/train.json",
    "rna_assisted": "seq2neo/train.rna-assisted.json",
}
KEY = LEDGER_COLUMNS[:5]


def _check_donor(source, prior, sample, frame, genome, capture):
    tag = sample["tag"]
    if (
        frame["tag"].unique().to_list() != [tag]
        or frame["fold"].unique().to_list() != [sample["selection_fold"]]
        or frame["row"].to_list() != list(range(len(frame)))
    ):
        raise ValueError(f"Donor, fold or order mismatch for {tag}")
    rows = list(labeled_rows(source))
    if frame.select(KEY).rows() != [(*k, y) for k, y, _ in rows]:
        raise ValueError(f"Different v5 alleles or labels for {tag}")
    controls = pl.read_csv(prior, separator="\t").rename(
        {"decision": "v2", "reasons": "v2_reasons"}
    )
    if not controls.equals(frame.select(controls.columns)):
        raise ValueError(f"Different v2 decisions or spans for {tag}")
    spans = [
        (c, pos, repeat_end(genome, c, pos, ref, alt))
        for (c, pos, ref, alt), _, _ in rows
    ]
    if [s[2] for s in spans] != frame["end0"].to_list() or disposition(
        spans, capture
    ) != frame["guard"].to_list():
        raise ValueError(f"Repeat guard or capture mismatch for {tag}")
    decisions = [select(row) for row in frame.iter_rows(named=True)]
    if any(
        (call.tier == "V2") != (before == "KEEP")
        for call, before in zip(decisions, frame["v2"], strict=True)
    ):
        raise ValueError(f"Lost or invented a baseline observation for {tag}")
    return rows, spans, decisions


def _write_arm(source, vcf, ledger, arm, rows, spans, decisions):
    held = []
    with (
        pysam.BGZFile(str(vcf), "w", index=None) as out,
        pysam.BGZFile(str(ledger), "w", index=None) as log,
        gzip.open(source, "rb") as header,
    ):
        for line in header:
            if line.startswith(b"#CHROM"):
                out.write(f"##seq2neo_subset={VERSION}\n##seq2neo_arm={arm}\n".encode())
                out.write(line)
                break
            out.write(line)
        log.write(("\t".join([*LEDGER_COLUMNS, "end0"]) + "\n").encode())
        for (key, label, raw), span, call in zip(rows, spans, decisions, strict=True):
            reason = call.reason(arm == "rna_assisted")
            if reason == ".":
                status = "KEEP"
                out.write(raw.encode())
            else:
                status = "HOLD"
                held.append(span)
            fields = (*key, label, status, reason, span[2])
            log.write(("\t".join(map(str, fields)) + "\n").encode())
    pysam.tabix_index(str(vcf), preset="vcf")
    return held


def arm_paths(sample: dict, arm: str) -> dict:
    if arm == "shared":
        return {
            "truth_vcf": sample["truth_vcf"],
            "withheld_bed": sample["withheld_bed"],
        }
    if arm != "rna_assisted":
        raise ValueError("Unknown training arm")
    return {
        "truth_vcf": "seq2neo/train.rna-assisted/" + Path(sample["truth_vcf"]).name,
        "withheld_bed": f"seq2neo/withheld.rna-assisted/{sample['tag']}.bed.gz",
    }


def write_donor(
    source: Path,
    prior: Path,
    sample: dict,
    frame: pl.DataFrame,
    genome,
    capture,
    root: Path,
    audit: Path,
) -> dict:
    """Project both arms and verify the exact VCF partition and the indexed masks."""
    rows, spans, decisions = _check_donor(source, prior, sample, frame, genome, capture)
    tag = sample["tag"]
    result = {}
    blocked = root / sample["reference_exclusion_bed"]
    blocked.parent.mkdir(parents=True, exist_ok=True)
    write_mask(blocked, spans)
    tiers = audit / f"decisions/{tag}.tsv.gz"
    tiers.parent.mkdir(parents=True, exist_ok=True)
    with pysam.BGZFile(str(tiers), "w", index=None) as log:
        log.write(b"row\ttier\tfirst_stop\n")
        for i, call in enumerate(decisions):
            log.write(f"{i}\t{call.tier}\t{call.failure}\n".encode())
    result["decisions_sha256"] = sha256(tiers)
    result["tiers"] = Counter(d.tier for d in decisions)
    for arm in MANIFESTS:
        s = sample | arm_paths(sample, arm)
        vcf = root / s["truth_vcf"]
        withheld = root / s["withheld_bed"]
        ledger = audit / f"ledgers/{arm}/{tag}.tsv.gz"
        for path in (vcf, withheld, ledger):
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.exists() or Path(f"{path}.tbi").exists():
                raise FileExistsError(path)
        held = _write_arm(source, vcf, ledger, arm, rows, spans, decisions)
        write_mask(withheld, held)
        counts = verify_partition(source, vcf, ledger)
        bases, protected = verify_masks(ledger, withheld, blocked)
        if (
            counts["source"] != sample["source_class_counts"]
            or min(counts["retained"].values()) <= 0
        ):
            raise ValueError(f"Missing source or empty class for {tag}")
        s.update(
            truth_vcf_sha256=sha256(vcf),
            truth_tbi_sha256=sha256(Path(f"{vcf}.tbi")),
            withheld_bed_sha256=sha256(withheld),
            withheld_tbi_sha256=sha256(Path(f"{withheld}.tbi")),
            reference_exclusion_bed_sha256=sha256(blocked),
            reference_exclusion_tbi_sha256=sha256(Path(f"{blocked}.tbi")),
            class_counts=counts["retained"],
            withheld_counts=counts["withheld"],
        )
        result[arm] = {
            "counts": counts,
            "sample": s,
            "ledger_sha256": sha256(ledger),
            "held_bases": bases,
            "protected_bases": protected,
        }
    return result


def evidence_index(root: Path, digest: str) -> dict:
    """Check the entire 29-donor bundle before materializing a new release."""
    doc = checked_json(root / "EVIDENCE.json", digest)
    expected = {f"t{i}.parquet" for i in range(29)} | {"READBACK.json"}
    if (
        doc["assembly"] != "GRCh38"
        or doc["reference_sha256"] != FASTA_SHA
        or doc["audit"] != AUDIT_SHA
        or set(doc["sha256"]) != expected
        or doc["counts"]["rows"] != sum(TRAIN_COUNTS.values())
        or doc["counts"]["somatic"] != TRAIN_COUNTS["Somatic"]
    ):
        raise ValueError("Incomplete or incompatible evidence")
    for rel, pin in doc["sha256"].items():
        sha256(root / rel, pin)
    return doc


def manifest(source: dict, arm: str, samples: list[dict]) -> dict:
    if arm not in MANIFESTS:
        raise ValueError("Unknown training arm")
    if [s["tag"] for s in samples] != [s["tag"] for s in source["samples"]]:
        raise ValueError("Unexpected donor order")
    assisted = arm == "rna_assisted"
    policy = source["policy"] | {
        "labels": (
            "Shared labels plus RNA-supported additions. Use only for a separate mixed training experiment."
            if assisted
            else "One DNA-selected label set for both DNA and paired DNA plus RNA experiments."
        ),
        "comparison": "Do not pool arms. Keep both views of a donor in the same fold.",
    }
    doc = source | {
        "arm": arm,
        "requires_rna_selection": assisted,
        "samples": samples,
        "version": VERSION,
        "policy": policy,
    }
    for field in ("class_counts", "withheld_counts"):
        totals = Counter()
        for sample in samples:
            totals.update(sample[field])
        doc[field] = totals
    return doc


def stage(
    catalog: Path, inputs: Path, evidence_sha256: str, protocol: Path, destination: Path
) -> str:
    """Build only in a fresh directory. The catalog and all inputs remain read-only."""
    previous = catalog / V2_DATA
    checks = catalog / V2_CHECKS
    verify_release(catalog, previous, checks, guarded=True)
    index = checked_json(previous / "INDEX.json", GUARDED_SHA)
    parent = checked_json(checks / "partition.json", GUARDED_PARTITION_SHA)
    train = checked_json(
        previous / MANIFESTS["shared"], index["sha256"][MANIFESTS["shared"]]
    )
    sha256(protocol, PROTOCOL_SHA)
    sha256(Path(index["reference"]), FASTA_SHA)
    sha256(Path(index["reference"] + ".fai"), FAI_SHA)
    for file, pin in index["generator_sha256"].items():
        sha256(Path(__file__).with_name(file), pin)
    evidence = evidence_index(inputs, evidence_sha256)

    destination.mkdir(mode=0o700)
    root, audit = destination / DATA, destination / CHECKS
    (root / "seq2neo").mkdir(parents=True)
    (audit / "evidence").mkdir(parents=True)
    shutil.copyfile(protocol, audit / "PROTOCOL.md")
    sha256(audit / "PROTOCOL.md", PROTOCOL_SHA)
    for name, pin in (evidence["sha256"] | {"EVIDENCE.json": evidence_sha256}).items():
        shutil.copyfile(inputs / name, audit / "evidence" / name)
        sha256(audit / "evidence" / name, pin)
    bed = train["capture_bed"]
    (root / bed).parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(previous / bed, root / bed)
    sha256(root / bed, index["sha256"][bed])
    capture = capture_intervals(root / bed)
    samples = {arm: [] for arm in MANIFESTS}
    receipts = {}
    with pysam.FastaFile(index["reference"]) as genome:
        for old in train["samples"]:
            tag = old["tag"]
            source = catalog / V5 / old["truth_vcf"]
            sha256(source, old["source_sha256"])
            ledger = checks / f"ledgers/{tag}.tsv.gz"
            sha256(ledger, parent["samples"][tag]["ledger_sha256"])
            frame = pl.read_parquet(audit / f"evidence/{tag}.parquet")
            result = write_donor(
                source, ledger, old, frame, genome, capture, root, audit
            )
            for arm in MANIFESTS:
                s = result[arm].pop("sample")
                if (
                    s["reference_exclusion_bed_sha256"]
                    != old["reference_exclusion_bed_sha256"]
                ):
                    raise ValueError("Original positive exclusion mask changed")
                samples[arm].append(s)
            receipts[tag] = result
    totals = {}
    documents = {}
    for arm, rel in MANIFESTS.items():
        doc = manifest(train, arm, samples[arm])
        documents[arm] = doc
        totals[arm] = {
            "source": doc["source_class_counts"],
            "retained": doc["class_counts"],
            "withheld": doc["withheld_counts"],
        }
        if any(
            totals[arm]["retained"][k] + totals[arm]["withheld"][k] != n
            for k, n in TRAIN_COUNTS.items()
        ):
            raise ValueError("Class totals do not reconcile")
        save(root / rel, doc)
    files = {
        str(f.relative_to(root)): sha256(f) for f in root.rglob("*") if f.is_file()
    }
    if len(files) != 29 * 10 + 3:
        raise ValueError("Incomplete paired release inventory")
    for file in (
        "evosomatic_inputs.py",
        "verify_seq2neo_refinement.py",
        "seq2neo_v3.py",
        "seq2neo_v3_release.py",
    ):
        index["generator_sha256"][file] = sha256(Path(__file__).with_name(file))
    index.update(
        version=VERSION,
        checks=CHECKS,
        comparison_sha256=GUARDED_SHA,
        evidence_sha256=evidence_sha256,
        protocol_sha256=PROTOCOL_SHA,
        policy=documents["shared"]["policy"],
        sha256=files,
        statistics=totals["shared"],
        rna_assisted_statistics=totals["rna_assisted"],
        seq2neo={
            "train": MANIFESTS["shared"],
            "rna_assisted": MANIFESTS["rna_assisted"],
        },
    )
    save(root / "INDEX.json", index)
    digest = sha256(root / "INDEX.json")
    save(
        audit / "partition.json",
        {
            "totals": totals,
            "samples": receipts,
            "dataset_sha256": digest,
            "previous_partition_sha256": GUARDED_PARTITION_SHA,
        },
    )
    return digest


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("inputs", type=Path, help="Directory containing EVIDENCE.json")
    parser.add_argument("evidence_sha256", help="Trusted SHA-256 of EVIDENCE.json")
    parser.add_argument("protocol", type=Path)
    parser.add_argument("destination", type=Path)
    print(stage(**vars(parser.parse_args())))
