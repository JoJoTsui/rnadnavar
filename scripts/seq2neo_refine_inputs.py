"""Assemble train-only DNA evidence from the pinned Seq2Neo v5 label audit."""

import argparse
import csv
import gzip
import json
import os
from collections import Counter
from pathlib import Path

import polars as pl
import pysam

from scripts.evosomatic_inputs import FASTA_SHA, TRAIN, save, sha256

Allele = tuple[str, int, str, str]
V5 = "model-inputs-v5"
AUDIT = "operations/seq2neo-label-audit-20261227"
V5_SHA = "79c55071d6d8cf4888e613464e78452b903a258cb2287526ed2fb0029ace18de"
AUDIT_SHA = "39d2a21de175029c4b6e30a5568dc34560a6467c801ce6dd5360c13bbb13a723"
TRAIN_COUNTS = {"Germline": 607973, "Somatic": 9116}


def checked_json(path: Path, digest: str) -> dict:
    sha256(path, digest)
    return json.loads(path.read_text())


def v5_inputs(catalog: Path):
    root = catalog / V5
    index = checked_json(root / "INDEX.json", V5_SHA)
    train, valid, roster = [
        checked_json(root / k, index["sha256"][k])
        for k in ("seq2neo/train.json", "seq2neo/valid.json", "seq2neo/cohort.json")
    ]
    donors = {s["sample_id"] for s in train["samples"]}
    report = {s["sample_id"] for s in valid["samples"]}
    if (
        index["assembly"] != "GRCh38"
        or index["reference_sha256"] != FASTA_SHA
        or train["chromosomes"] != TRAIN
        or train["class_counts"] != TRAIN_COUNTS
        or train["formal_fit_authorized"]
        or train["use"] != "retrospective_development"
        or roster["policy"]["calibration"] != "HOLD"
        or roster["policy"]["training_roles"] != ["train"]
        or len(donors) != len(train["samples"])
        or len(donors) != 29
        or len(report) != 7
        or donors & report
        or any(
            s["split"] != "train" or s["selection_fold"] not in range(5)
            for s in train["samples"]
        )
    ):
        raise ValueError("Unexpected development cohort or release")
    return index, train


def labeled_rows(path: Path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, filt, info = line.rstrip().split("\t")
            values = dict(v.split("=", 1) for v in info.split(";"))
            if (
                chrom not in TRAIN
                or filt != "PASS"
                or "," in alt
                or min(len(ref), len(alt)) != 1
                or (len(ref) != len(alt) and ref[0] != alt[0])
                or values["TRAINING_ELIGIBLE"] != "NO"
                or values["THREE_CLASS_POLICY"] != "separated_three_class_v2"
            ):
                raise ValueError("Unexpected source VCF row")
            label = {"germline": "G", "somatic": "S"}[values["DS_LABEL"]]
            yield (chrom, int(pos) - 1, ref, alt), label, line


def native_counts(path: Path, sample: str, keys: set[Allele]) -> dict:
    """An explicit DP does not imply that the biallelic AD sum reaches DP."""
    records = {}
    with pysam.TabixFile(str(path)) as vcf:
        header = next(h for h in vcf.header if h.startswith("#CHROM\t"))
        if header.split("\t")[9:] != [sample]:
            raise ValueError("Unexpected native tumor sample")
        for chrom in TRAIN:
            if chrom not in vcf.contigs:
                continue
            for line in vcf.fetch(chrom):
                c, pos, _, ref, alt, rest = line.split("\t", 5)
                key = (c, int(pos) - 1, ref, alt)
                if key not in keys:
                    continue
                if key in records:
                    raise ValueError("Duplicate native allele")
                _, status, info, fmt, values = rest.split("\t")
                raw = dict(zip(fmt.split(":"), values.split(":")))
                dp, gq = (raw.get(name, ".") for name in ("DP", "GQ"))
                ad = raw.get("AD", ".").split(",")
                records[key] = (
                    status,
                    int(dp) if dp.isdigit() else None,
                    sum(map(int, ad))
                    if len(ad) == 2 and all(k.isdigit() for k in ad)
                    else None,
                    int(ad[1]) if len(ad) == 2 and ad[1].isdigit() else None,
                    int(gq) if gq.isdigit() else None,
                    "OLD_MULTIALLELIC=" in info,
                )
    return records


def read_dna(path: Path, keys: dict[Allele, str]) -> dict:
    """Retain only the v5 positive keys. Historical reference rows supply no labels."""
    evidence = {}
    with gzip.open(path, "rt") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        if header[:7] != "chrom pos0 ref alt label source common".split():
            raise ValueError("Wrong DNA evidence schema")
        for row in reader:
            if row[4] == "E":
                continue
            k = row[0], int(row[1]), row[2], row[3]
            if k in evidence or keys.get(k) != row[4] or row[4] not in {"G", "S"}:
                raise ValueError("Unexpected, duplicated or relabeled DNA record")
            evidence[k] = dict(zip(header[7:], map(int, row[7:]), strict=True))
    if evidence.keys() != keys.keys():
        raise ValueError("Missing DNA evidence for a released positive")
    return evidence


def audit_sources(catalog: Path):
    root = catalog / AUDIT
    audit = checked_json(root / "INDEX.json", AUDIT_SHA)
    if audit["release_digest"] != V5_SHA:
        raise ValueError("Different audit baseline")
    pins = audit["sha256"]
    receipts = {}
    for name in ("native-trace", "lineage", "verified-audit", "rna"):
        rel = f"receipts/{name}.json"
        receipts[name] = checked_json(root / rel, pins[rel])
    path = "links/somatic_sources.tsv.gz"
    sha256(root / path, pins[path])
    somatic = {}
    with gzip.open(root / path, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tag = row["tag"]
            if not tag.startswith("t"):
                continue
            k = tag, row["chrom"], int(row["pos0"]), row["ref"], row["alt"]
            if k in somatic or row["label"] != "S":
                raise ValueError("Invalid Somatic source")
            somatic[k] = row
    if len(somatic) != TRAIN_COUNTS["Somatic"]:
        raise ValueError("Incomplete Somatic source")
    return receipts, somatic


def native_vcf(catalog: Path, sample: str, tag: str, trace: dict):
    state = (
        catalog
        / "workflow/seq2neo/shared/output_three_class_v2_20260919"
        / sample
        / "state.json"
    )
    run = checked_json(state, trace["hashes"][str(state)])
    record = trace["receipts"][tag]
    if run["sample_id"] != sample or not record["sample_checked"]:
        raise ValueError("Unverified caller pairing")
    (path,) = [Path(k) for k, v in run["source_hashes"].items() if v == record["vcf"]]
    sha256(path, record["vcf"])
    sha256(Path(str(path) + ".tbi"), record["tbi"])
    return path, path.parent.name.split("_vs_")[0]


def donor_frame(catalog, work, index, sample, tag, receipts, somatic):
    vcf = catalog / V5 / sample["truth_vcf"]
    sha256(vcf, index["sha256"][sample["truth_vcf"]])
    sha256(Path(str(vcf) + ".tbi"), index["sha256"][sample["truth_vcf"] + ".tbi"])
    keys = {k: y for k, y, _ in labeled_rows(vcf)}
    if Counter(keys.values()) != {y[0]: n for y, n in sample["class_counts"].items()}:
        raise ValueError("Unexpected source allele inventory")
    rel = f"evidence/{tag}.tsv.gz"
    sha256(work / rel, receipts["verified-audit"]["hashes"][rel])
    dna = read_dna(work / rel, keys)
    trace = receipts["native-trace"]
    path, tumor = native_vcf(catalog, sample["sample_id"], tag, trace)
    native = native_counts(path, tumor, set(keys))
    if len(native) != trace["receipts"][tag]["caller_matched"]:
        raise ValueError("Different native allele coverage")
    prior = work / f"lineage/{tag}.tsv.gz"
    sha256(prior, receipts["lineage"]["donors"][tag]["output_sha"])
    rows = []
    with gzip.open(prior, "rt") as f:
        lineage = csv.DictReader(f, delimiter="\t")
        for (k, label), old in zip(keys.items(), lineage, strict=True):
            c, p, ref, alt = k
            if (
                old["chrom"],
                int(old["pos0"]),
                old["ref"],
                old["alt"],
                old["label"],
            ) != (*k, label):
                raise ValueError("Provenance key does not match ordered v5 allele")
            caller, dp, ad, alt_ad, gq, multi = native.get(
                k, ("absent", None, None, None, None, False)
            )
            if label == "G":
                if (
                    caller != "GERMLINE"
                    or old["ds_dp"] != str(dp)
                    or old["ds_alt"] != str(alt_ad)
                ):
                    raise ValueError("Native Germline classification changed")
                primary = True
                passes = None
            else:
                src = somatic[(tag, *k)]
                primary = src["baseline_branch"] == "retained_dna_baseline"
                if (old["consensus_dna"], old["rescue"]) != (
                    ("YES", "NO") if primary else ("NO", "YES")
                ) or (src["flag_consensus"], src["flag_rescue"]) != (
                    ("1", "0") if primary else ("0", "1")
                ):
                    raise ValueError("Inconsistent RNA rescue flags")
                passes = int(src["dna_pass_count"])
            rows.append(
                dict(
                    tag=tag,
                    fold=sample["selection_fold"],
                    chrom=c,
                    pos0=p,
                    ref=ref,
                    alt=alt,
                    label=label,
                    kind="SNV" if len(ref) == len(alt) == 1 else "INDEL",
                    dna_primary=primary,
                    pass_count=passes,
                    caller=caller,
                    dp=dp,
                    ad_sum=ad,
                    ad_alt=alt_ad,
                    gq=gq,
                    old_multi=multi,
                    **dna[k],
                )
            )
    return pl.from_dicts(rows, infer_schema_length=None)


def assemble(catalog: Path, work: Path, dest: Path, pilot: bool = False):
    index, train = v5_inputs(catalog)
    receipts, somatic = audit_sources(catalog)
    dest.mkdir(parents=True, exist_ok=True)
    digests = {}
    for i, sample in enumerate(train["samples"]):
        tag = f"t{i}"
        frame = donor_frame(catalog, work, index, sample, tag, receipts, somatic)
        target = dest / f"{tag}.parquet"
        tmp = target.with_suffix(".partial")
        frame.write_parquet(tmp)
        if not pl.read_parquet(tmp).equals(frame):
            raise ValueError("Evidence write mismatch")
        tmp.replace(target)
        digests[tag] = sha256(target)
        print(tag, frame.height, flush=True)
        if pilot:
            return
    marker = dest / "complete.json"
    tmp = marker.with_suffix(".partial")
    save(
        tmp,
        dict(
            source=V5_SHA,
            audit=AUDIT_SHA,
            script=sha256(Path(__file__)),
            tables=digests,
        ),
    )
    tmp.replace(marker)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("audit_work", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--pilot", action="store_true", help="Check the first training donor only."
    )
    args = parser.parse_args()
    assemble(args.catalog, args.audit_work, args.output, args.pilot)
