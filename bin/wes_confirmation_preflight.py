"""Inventory archived paired WES evidence for tumor-in-normal assessment."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path


def paired_snv_counts(format_names, normal_fields, tumor_fields):
    """Return observed biallelic AD pairs or None for missing data."""
    if format_names.count("AD") != 1:
        return None
    idx = format_names.index("AD")
    pairs = []
    for fields in (normal_fields, tumor_fields):
        if idx >= len(fields):
            return None
        values = fields[idx].split(",")
        if len(values) != 2 or any(not v.isascii() or not v.isdecimal() for v in values):
            return None
        try:
            ref, alt = map(int, values)
        except ValueError:
            return None
        if ref + alt == 0:
            return None
        pairs.append((ref, alt))
    return tuple(pairs)


def scan(path, expected_normal, expected_tumor):
    counts = Counter()
    roles = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith(("##normal_sample=", "##tumor_sample=")):
                name, value = line.strip().lstrip("#").split("=", 1)
                if name in roles:
                    raise ValueError(f"Repeated sample role in {path}")
                roles[name] = value
            elif line.startswith("#CHROM\t"):
                samples = line.strip().split("\t")[9:]
                break
        else:
            raise ValueError(f"Missing VCF column header in {path}")
        if (roles != {"normal_sample": expected_normal, "tumor_sample": expected_tumor}
                or len(set(samples)) != 2 or sorted(samples) != sorted(roles.values())):
            raise ValueError(f"Unexpected paired VCF role binding in {path}")
        normal, tumor = (9 + samples.index(roles[f"{role}_sample"]) for role in ("normal", "tumor"))
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 11:
                raise ValueError(f"Unexpected VCF record width in {path}")
            ref, alt, filt = fields[3:5] + fields[6:7]
            if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt:
                continue
            counts["biallelic_snv"] += 1
            counts["pass_snv"] += filt == "PASS"
            ad = paired_snv_counts(fields[8].split(":"), fields[normal].split(":"), fields[tumor].split(":"))
            if ad is None:
                counts["missing_or_noninformative_paired_ad"] += 1
                continue
            counts["paired_ad"] += 1
            if ad[1][1] > 0:
                counts["tumor_alt_observed"] += 1
                counts["normal_alt_also_observed"] += ad[0][1] > 0
                counts["pass_tumor_alt_observed"] += filt == "PASS"
                counts["pass_normal_alt_also_observed"] += filt == "PASS" and ad[0][1] > 0
    return dict(counts)


def read(path):
    return json.loads(path.read_text())


def digest(path):
    value = sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1 << 20), b""):
            value.update(data)
    return value.hexdigest()


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("review", "fingerprint", "specimen", "output"):
        p.add_argument(f"--{name}", type=Path, required=True)
    args = p.parse_args()
    review = read(args.review)
    catalog, = [Path(x) for x in review["source_sha256"] if Path(x).name == "all44-screen.json"]
    if digest(catalog) != review["source_sha256"][str(catalog)]:
        raise ValueError("Alignment catalog differs from the reviewed source")
    pins = {str(path): digest(path) for path in (args.review, args.fingerprint, args.specimen, catalog, Path(__file__))}
    fingerprints = read(args.fingerprint)
    specimens = read(args.specimen)
    if (fingerprints["status"] != "IDENTITY_QC_ONLY"
            or fingerprints["source_sha256"].get(str(catalog)) != pins[str(catalog)]
            or any(receipt["source_sha256"].get(str(args.review)) != pins[str(args.review)]
                   for receipt in (fingerprints, specimens))):
        raise ValueError("Fingerprint or specimen receipt is not bound to this review")
    expected = set(review["sample_receipts"])
    for records in (fingerprints["identity_rows"], specimens["samples"]):
        roster = [r["sample"] for r in records]
        if len(roster) != len(expected) or set(roster) != expected:
            raise ValueError("Fingerprint or specimen roster mismatch")
    same = {r["sample"] for r in fingerprints["identity_rows"] if r["screen"] == "pass"}
    blood = {r["sample"] for r in specimens["samples"] if r["status"] == "peripheral_blood_lymphocytes"}
    scope = same & blood
    if not scope:
        raise ValueError("No fingerprint-matched blood-normal pairs")
    outside = {"identity_not_passed": sorted(expected - same), "blood_tissue_unresolved": sorted(same - blood)}
    rows = {}
    for entry in read(catalog)["samples"]:
        sample = entry["sample_id"]
        if sample not in scope:
            continue
        if sample in rows:
            raise ValueError("Repeated sample in alignment catalog")
        normal = Path(entry["sources"]["normal"]["bam"]).name.split(".", 1)[0]
        tumor = Path(entry["sources"]["tumor"]["bam"]).name.split(".", 1)[0]
        sample_root = Path(entry["sources"]["normal"]["bam"]).parents[3]
        folder = sample_root / "variant_calling" / "mutect2" / f"{tumor}_vs_{normal}"
        stem = folder / f"{tumor}_vs_{normal}.mutect2"
        row = {}
        for key, suffix in (("raw", ".vcf.gz"), ("filtered", ".filtered.vcf.gz")):
            path = Path(str(stem) + suffix)
            pins[str(path)] = digest(path)
            row[key] = scan(path, normal, tumor)
            if digest(path) != pins[str(path)]:
                raise ValueError(f"Archived VCF changed during inventory: {path}")
        for key, suffix in (("contamination", ".contamination.table"), ("segmentation", ".segmentation.table")):
            path = Path(str(stem) + suffix)
            pins[str(path)] = digest(path)
            with path.open() as stream:
                row[f"{key}_fields"] = next(line.strip().split("\t") for line in stream if not line.startswith("#"))
        rows[sample] = row
    if rows.keys() != scope:
        raise ValueError("Incomplete sample preflight")
    result = {"status": "INPUT_INVENTORY_ONLY", "samples": rows, "excluded": outside, "training_labels_attached": 0,
              "source_sha256": pins}
    tmp = args.output.with_suffix(".partial")
    with tmp.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    tmp.replace(args.output)
    print("Verified paired input files for", len(rows), "samples")


if __name__ == "__main__":
    main()
