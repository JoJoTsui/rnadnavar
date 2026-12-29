"""Prepare the frozen R16 DNA roster and Seq2Neo v6 development inputs."""

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import tempfile
from bisect import bisect_right
from collections import Counter
from pathlib import Path
from statistics import median

import numpy as np
import pysam

PRIMARY = {"TRAINING_ELIGIBLE=NO", "THREE_CLASS_POLICY=separated_three_class_v2"}
LABELS = ("Reference", "Germline", "Somatic")
TRAIN = [f"chr{i}" for i in range(2, 21)]
VALID = ["chr21", "chr22"]
# R16 round16_core.tags("batch") concatenates BASE and NEW before permuting.
# Alphabetical part order changes which alleles get each seeded permutation.
DNA_ORDER = [
    "H1437",
    "H2009",
    "HCC1937",
    "WES",
    "Low1437",
    "Low2009",
    *(f"{donor}-chr{c}" for c in range(5, 9) for donor in ("H1437", "H2009")),
]
QUALITY_SHA = "8dca61464dd3ba414a8f6e329a52c3042fb300fe1b6ddfda655c312b18286a90"
FASTA_SHA = "93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564"
FAI_SHA = "edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b"
CAPTURE_SHA = "5ed0875f4c1333d2e40131666b08b485f1f4ea17639b106dc9180d9759896616"
EXPANDED_SHA = "103dd571c7dcd20c4db0224189cdf6de4aacc85b87e1f39b6583d2ae8dd95e74"
V5_SHA = {
    "train": "6ceeb89337bbbb81ca0ae20d65212142549added8ce9b5bf7f7029e8767f6917",
    "valid": "fafabcb157397859145a35cfdc518d35d4e76a36cfed0da720207e325b95dca6",
}
RECEIPTS_SHA = {
    "train": "7eb9274900f5dd13c2e443e0f79c68571686d49d6944d93b3279b53cd1b2f413",
    "valid": "3b88894ae485f9cef1b338eccca4ac8cd3529bc0fb905e13d985709343f34107",
}


def sha256(path: Path, expected=None):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    digest = h.hexdigest()
    if expected is not None and digest != expected:
        raise ValueError(f"Checksum mismatch for {path}: {digest}")
    return digest


def save(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def capture_intervals(bed):
    intervals = {}
    with bed.open() as f:
        for line in f:
            chrom, start, end = line.split()[:3]
            start, end = int(start), int(end)
            rows = intervals.setdefault(chrom, [])
            if start < 0 or start >= end or (rows and start < rows[-1][0]):
                raise ValueError(f"Malformed or unsorted interval in {bed}")
            if rows and start <= rows[-1][1]:
                rows[-1] = rows[-1][0], max(rows[-1][1], end)
            else:
                rows.append((start, end))
    return intervals


def covered(intervals, chrom, pos, ref):
    # VCF POS is one-based. The entire REF must fit inside one merged BED interval.
    spans = intervals.get(chrom, ())
    start = pos - 1
    i = bisect_right(spans, (start, float("inf"))) - 1
    return i >= 0 and start + len(ref) <= spans[i][1]


def rna_input(directory, original, name, split, chroms):
    receipt = directory / "receipt.json"
    meta = json.loads(receipt.read_text())
    if (
        meta["sample_id"] != name
        or meta["split"] != split
        or set(meta["counts"]) != set(chroms)
        or meta["source"] != original["bam"]
        or meta["source_bytes"] != original["bam_bytes"]
        or meta["source_bai_sha256"] != original["bai_sha256"]
        or meta["policy_sha256"] != QUALITY_SHA
        or not 0 < meta["normalized"] <= sum(meta["counts"].values())
    ):
        raise ValueError(f"Wrong RNA derivative for {name}")
    bam = directory / "tumor_rna.bam"
    bai = directory / "tumor_rna.bam.bai"
    sha256(bai, meta["bai_sha256"])
    with pysam.AlignmentFile(str(bam), "rb", require_index=True) as reads:
        idx = {s.contig: s.total for s in reads.get_index_statistics() if s.total}
    if idx != {c: n for c, n in meta["counts"].items() if n}:
        raise ValueError(f"Unexpected RNA counts or chromosomes for {name}")
    return {
        "bam": str(bam),
        "bai": str(bai),
        "bam_receipt_sha256": meta["bam_sha256"],
        "bam_bytes": bam.stat().st_size,
        "bai_sha256": meta["bai_sha256"],
        "receipt": str(receipt),
        "receipt_sha256": sha256(receipt),
        "quality_policy": meta["quality_policy"],
        "normalized": meta["normalized"],
        "records": sum(idx.values()),
    }


def export_roster(archive, output, chromosomes):
    """Keep the original post-mask row order, reading only identity and label columns."""
    counts = Counter()
    with np.load(archive) as part, pysam.BGZFile(str(output), "w", index=None) as out:
        out.write(b"donor\tchrom\tpos1\tref\talt\tlabel\n")
        for donor, key, label in zip(
            part["donor"], part["keys"], part["label"], strict=True
        ):
            chrom, pos, ref, alt = key.split("\t")
            if (
                chrom not in chromosomes
                or int(pos) < 1
                or label not in (0, 1, 2)
                or ref == alt
                or set(ref + alt) - set("ACGT")
            ):
                raise ValueError(f"Invalid DNA roster entry in {archive}")
            name = LABELS[label]
            out.write(f"{donor}\t{key}\t{name}\n".encode())
            counts[name] += 1
    return counts


def write_truth(source: Path, output: Path, chromosomes, fasta) -> Counter:
    """Return all source counts, emitting only the two reviewed variant classes."""
    counts = Counter()
    header = [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38",
        "##source=seq2neo_v5_primary_v1",
    ]
    header.extend(
        f"##contig=<ID={c},length={fasta.get_reference_length(c)}>" for c in chromosomes
    )
    header.extend(
        [
            '##INFO=<ID=DS_LABEL,Number=1,Type=String,Description="CVC development pseudo-label">',
            '##INFO=<ID=TRAINING_ELIGIBLE,Number=1,Type=String,Description="Original review status">',
            '##INFO=<ID=THREE_CLASS_POLICY,Number=1,Type=String,Description="Original workflow policy">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        ]
    )
    with (
        pysam.TabixFile(str(source)) as rows,
        pysam.BGZFile(str(output), "w", index=None) as dest,
    ):
        dest.write(("\n".join(header) + "\n").encode())
        seen = set()
        for line in rows.fetch():
            chrom, pos, _, ref, alt, _, label, info = line.split("\t")
            if (
                chrom not in chromosomes
                or label not in LABELS
                or set(info.split(";")) != PRIMARY
            ):
                raise ValueError(
                    f"Unexpected primary record in {source} at {chrom}:{pos}"
                )
            counts[label] += 1
            if label == "Reference":
                continue
            start = int(pos) - 1
            if (
                not alt
                or not ref
                or alt == ref
                or set(ref + alt) - set("ACGT")
                or fasta.fetch(chrom, start, start + len(ref)).upper() != ref
            ):
                raise ValueError(f"Invalid allele in {source} at {chrom}:{pos}")
            key = chrom, start, ref, alt
            if key in seen:
                raise ValueError(f"Repeated allele in {source} at {chrom}:{pos}")
            seen.add(key)
            dest.write(
                f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tDS_LABEL={label.lower()};{info}\n".encode()
            )
    pysam.tabix_index(str(output), preset="vcf")
    return counts


def seq2neo(root, output, split, fasta):
    manifest = root / f"model-inputs-v3/development/seq2neo_v5_{split}.json"
    sha256(manifest, V5_SHA[split])
    source = json.loads(manifest.read_text())
    release = Path(source["source_release"])
    receipts = release / f"{split}.receipts"
    sha256(receipts, RECEIPTS_SHA[split])
    by_donor = {}
    for line in receipts.read_text().splitlines():
        digest, path = line.split()
        sha256(release / path, digest)
        receipt = json.loads((release / path).read_text())
        if receipt["role"] != split or receipt["reference"] != FASTA_SHA:
            raise ValueError(f"Wrong role or reference in {path}")
        by_donor[receipt["sample"]] = receipt["files"]
    chroms = TRAIN if split == "train" else VALID
    samples = []
    total = Counter()
    folder = output / "seq2neo" / split
    folder.mkdir(parents=True)
    for row in source["samples"]:
        name = row["sample_id"]
        paths = {}
        hashes = by_donor.pop(name)
        for role, assay in (
            ("normal_dna", "normal"),
            ("tumor_dna", "tumor"),
            ("tumor_rna", "rna"),
        ):
            bam = Path(row[role])
            bai = Path(str(bam) + ".bai")
            with pysam.AlignmentFile(str(bam), "rb", require_index=True) as reads:
                if any(
                    reads.get_reference_length(c) != fasta.get_reference_length(c)
                    for c in chroms
                ):
                    raise ValueError(f"Incompatible reference in {bam}")
            paths[role] = {
                "bam": str(bam),
                "bai": str(bai),
                "bam_bytes": bam.stat().st_size,
                "bam_receipt_sha256": hashes[assay],
                "bai_sha256": sha256(bai),
            }
        original_rna = paths["tumor_rna"]
        paths["tumor_rna"] = rna_input(
            root / "alignments/seq2neo_star_v1" / name,
            original_rna,
            name,
            split,
            chroms,
        )
        primary = Path(row["vcf"])
        sha256(primary, row["vcf_sha256"])
        sha256(Path(str(primary) + ".tbi"), row["vcf_tbi_sha256"])
        dest = folder / f"{name}.vcf.gz"
        counts = write_truth(primary, dest, chroms, fasta)
        if counts != Counter(row["class_counts"]):
            raise ValueError(f"Source counts differ for {name}")
        total.update(counts)
        samples.append(
            {
                "sample_id": name,
                "split": split,
                "selection_fold": row["selection_fold"],
                "alignments": paths,
                "source_tumor_rna": original_rna,
                "primary_vcf": str(primary),
                "primary_sha256": row["vcf_sha256"],
                "truth_vcf": str(dest.relative_to(output)),
                "truth_vcf_sha256": sha256(dest),
                "truth_tbi_sha256": sha256(Path(str(dest) + ".tbi")),
                "class_counts": {k: counts[k] for k in LABELS[1:]},
                "omitted_reference": counts["Reference"],
                "withheld_supplement": row["excluded_supplement_rows"]["total"],
            }
        )
        print(split, len(samples), counts, flush=True)
    if by_donor or total != Counter(source["primary_class_counts"]):
        raise ValueError(f"Incomplete {split} release")
    return {
        "split": split,
        "chromosomes": chroms,
        "source": str(manifest),
        "source_sha256": V5_SHA[split],
        "receipts": str(receipts),
        "receipts_sha256": RECEIPTS_SHA[split],
        "class_counts": {k: total[k] for k in LABELS[1:]},
        "omitted_reference": total["Reference"],
        "samples": samples,
    }


def dna_sources(artifacts, tag):
    if tag in ("WES", "WesDev"):
        for chrom in TRAIN if tag == "WES" else VALID:
            yield artifacts / "round10-wes-v1/discovery" / chrom
    elif tag.startswith("Low"):
        yield artifacts / "round11-dna-v1/discovery" / tag.replace("Low", "H", 1)
    elif "-" in tag:
        donor, chrom = tag.split("-")
        yield artifacts / "round15-dna-v1/new" / chrom / "discovery" / donor
    else:
        donor = "HCC1954" if tag == "CastleDev" else tag
        yield artifacts / "round9-castle-dna-v1/discovery" / f"natural-CASTLE-{donor}"


def discovery_inputs(folder, output, panel):
    receipt = folder / "complete.json"
    rec = json.loads(receipt.read_text())
    config = folder / "train.json"
    sha256(config, rec["train"]["source_config_sha256"])
    cfg = json.loads(config.read_text())
    bed = Path(cfg["regions"]["sources"][0]["path"])
    vcf = Path(cfg["training"]["truth_vcf"])
    expected = {(i["sample_id"], i["kind"]): i["sha256"] for i in rec["inputs"]}
    alignments = {}
    for sample in cfg["samples"]:
        for kind in ("bam", "bai"):
            if not Path(sample[kind]).stat().st_size:
                raise ValueError(f"Missing DNA input in {config}")
        alignments[sample["role"]] = {
            "sample_id": sample["sample_id"],
            "bam": sample["bam"],
            "bai": sample["bai"],
            "bam_receipt_sha256": expected[sample["sample_id"], "bam"],
            "bai_sha256": expected[sample["sample_id"], "bai"],
        }
    target = output / "dna_only/inputs" / panel
    target.mkdir(parents=True)
    dest = target / "truth.vcf.gz"
    shutil.copyfile(vcf, dest)
    tbi = target / "truth.vcf.gz.tbi"
    shutil.copyfile(Path(str(vcf) + ".tbi"), tbi)
    shutil.copyfile(bed, target / "core.bed")
    truth_sha = sha256(dest, rec["training_truth"])
    counts = Counter()
    with pysam.VariantFile(str(dest)) as truth:
        for row in truth.fetch():
            label = row.info["DS_LABEL"]
            if list(row.filter) != ["PASS"] or label not in ("germline", "somatic"):
                raise ValueError(f"Unexpected DNA truth class in {vcf}")
            counts[label.capitalize()] += 1
    return {
        "panel": panel,
        "class_counts": counts,
        "receipt": str(receipt),
        "receipt_sha256": sha256(receipt),
        "alignments": alignments,
        "source_bed": str(bed),
        "bed": str((target / "core.bed").relative_to(output)),
        "bed_sha256": sha256(target / "core.bed", rec["bed"]),
        "source_truth_vcf": str(vcf),
        "truth_vcf": str(dest.relative_to(output)),
        "truth_vcf_sha256": truth_sha,
        "truth_tbi_sha256": sha256(tbi, sha256(Path(str(vcf) + ".tbi"))),
    }


def dna_only(artifacts, output):
    folder = artifacts / "round15-dna-v1/inputs"
    source = folder / "expanded.json"
    sha256(source, EXPANDED_SHA)
    data = json.loads(source.read_text())
    parts = {}
    total = Counter()
    (output / "dna_only").mkdir()
    for tag, info in data["parts"].items():
        if tag in ("Low", "Indel"):
            continue
        split = "valid" if tag in ("CastleDev", "WesDev") else "train"
        archive = folder / f"{tag}.npz"
        sha256(archive, info["file"])
        dest = output / "dna_only" / f"{tag}.tsv.gz"
        counts = export_roster(archive, dest, VALID if tag == "WesDev" else TRAIN)
        unknown, *known = info["profile"]["labels"]
        if counts.total() != info["rows"] or [counts[k] for k in LABELS] != known:
            raise ValueError(f"Label count mismatch for {tag}")
        if split == "train":
            total.update(counts)
        parts[tag] = {
            "split": split,
            "roster": str(dest.relative_to(output)),
            "roster_sha256": sha256(dest),
            "source_sha256": info["file"],
            "class_counts": counts,
            "profile_unknown": unknown,
            "discovery": [
                discovery_inputs(
                    d, output, f"{tag}-{d.name}" if tag in ("WES", "WesDev") else tag
                )
                for d in dna_sources(artifacts, tag)
            ],
        }
        print(tag, counts, flush=True)
    if total.total() != data["rows"]:
        raise ValueError("Incomplete expanded DNA training cohort")
    return {
        "source": str(source),
        "source_sha256": EXPANDED_SHA,
        "parts": parts,
        "train_order": DNA_ORDER,
        "train_counts": total,
    }


def metrics(artifacts):
    table = artifacts / "round16-dna-v1/metrics.tsv"
    digest = sha256(
        table, "0be986d8c8b7cf79c6f55ca1d70b2ccf276ef1334a82ecc541a14cbc413c37aa"
    )
    with table.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    fits = table.parent / "fit/batch.json"
    fit_sha = sha256(
        fits, "5a4402b8fa31215b43be43bae87d09bb599c8bf60f89a82e50f8086c3cc7eaf2"
    )
    batch = json.loads(fits.read_text())
    if batch["stamp"]["input"] != EXPANDED_SHA:
        raise ValueError("R16 used a different training cohort")
    orders = {}
    controls = {}
    for arm in ("B1024", "B4096"):
        controls[arm] = {}
        for seed, expected in batch["runs"][arm].items():
            receipt = fits.parent / arm / seed / "complete.json"
            sha256(receipt, expected)
            fit = json.loads(receipt.read_text())
            pair = {"initial": fit["initial"], "order": fit["order"]}
            if fit["rows"] != 1360448 or orders.setdefault(seed, pair) != pair:
                raise ValueError(f"Unmatched R16 controls for order {seed}")
        for panel in ("CastleDev", "WesDev", "chr1", "Hs578", "HG008"):
            scores = {}
            for kind in ("snv", "indel"):
                values = [
                    r
                    for r in rows
                    if (r["arm"], r["panel"], r["kind"]) == (arm, panel, kind)
                ]
                if sorted(r["seed"] for r in values) != ["1212", "1213", "1214"]:
                    raise ValueError(f"Missing order for {arm} {panel} {kind}")
                scores[kind] = median(float(r["f1"]) for r in values)
            controls[arm][panel] = scores
    return {
        "source": str(table),
        "sha256": digest,
        "dna_only_median_f1": controls,
        "fit_index": str(fits),
        "fit_index_sha256": fit_sha,
        "orders": orders,
    }


def verify(output: Path):
    """Reconcile each indexed VCF with its source and every replay row with the DNA archive."""
    index = json.loads((output / "INDEX.json").read_text())
    if (
        index["assembly"] != "GRCh38"
        or index["reference_sha256"] != FASTA_SHA
        or index["capture_sha256"] != CAPTURE_SHA
        or index["fai_sha256"] != FAI_SHA
    ):
        raise ValueError("Unexpected build or capture source")
    sha256(Path(index["reference"] + ".fai"), FAI_SHA)
    sha256(Path(index["capture_source"]), CAPTURE_SHA)
    for path, digest in index["sha256"].items():
        sha256(output / path, digest)
    summary = {}
    ids, assays = set(), set()
    for role, n, chroms in (("train", 29, TRAIN), ("valid", 7, VALID)):
        doc = json.loads((output / f"seq2neo/{role}.json").read_text())
        src = Path(doc["source"])
        sha256(src, V5_SHA[role])
        samples = json.loads(src.read_text())["samples"]
        counts = Counter()
        captured = Counter()
        variants = Counter()
        captured_types = Counter()
        rna_records = normalized = 0
        intervals = capture_intervals(output / doc["capture_bed"])
        if set(intervals) != set(chroms):
            raise ValueError(f"Wrong capture chromosomes for {role}")
        if len(samples) != n or doc["split"] != role or doc["chromosomes"] != chroms:
            raise ValueError(f"Bad {role} manifest")
        for row, original in zip(doc["samples"], samples, strict=True):
            donor = row["sample_id"]
            if (
                donor in ids
                or row["split"] != role
                or donor != original["sample_id"]
                or row["selection_fold"] != original["selection_fold"]
                or row["primary_vcf"] != original["vcf"]
                or row["primary_sha256"] != original["vcf_sha256"]
                or row["omitted_reference"] != original["class_counts"]["Reference"]
                or row["withheld_supplement"]
                != original["excluded_supplement_rows"]["total"]
            ):
                raise ValueError(f"Donor or fold mismatch: {donor}")
            ids.add(donor)
            for assay in ("tumor_dna", "normal_dna", "tumor_rna"):
                bam = (
                    row["source_tumor_rna"]
                    if assay == "tumor_rna"
                    else row["alignments"][assay]
                )
                if bam["bam"] != original[assay] or bam["bam_receipt_sha256"] in assays:
                    raise ValueError(f"Wrong or reused {assay} in {donor}")
                assays.add(bam["bam_receipt_sha256"])
            rna = row["alignments"]["tumor_rna"]
            if rna != rna_input(
                Path(rna["bam"]).parent, row["source_tumor_rna"], donor, role, chroms
            ):
                raise ValueError(f"Changed RNA derivative for {donor}")
            rna_records += rna["records"]
            normalized += rna["normalized"]
            primary = Path(original["vcf"])
            sha256(primary, original["vcf_sha256"])
            expected = {}
            with gzip.open(primary, "rt") as source:
                for line in source:
                    if line.startswith("#"):
                        continue
                    c, p, _, r, a, _, label, _ = line.split("\t")
                    if label != "Reference":
                        expected[c, int(p), r, a] = label.lower()
            tally = Counter()
            with pysam.VariantFile(str(output / row["truth_vcf"])) as truth:
                for chrom in chroms:
                    for v in truth.fetch(chrom):
                        if not v.ref or not v.alts or len(v.alts) != 1:
                            raise ValueError(f"Expected a biallelic record in {donor}")
                        (alt,) = v.alts
                        label = v.info["DS_LABEL"]
                        if (
                            list(v.filter) != ["PASS"]
                            or v.info["TRAINING_ELIGIBLE"] != "NO"
                            or v.info["THREE_CLASS_POLICY"]
                            != "separated_three_class_v2"
                            or expected.pop((chrom, v.pos, v.ref, alt), None) != label
                        ):
                            raise ValueError(f"Changed label in {donor}")
                        tally[label.capitalize()] += 1
                        variant = "snv" if len(v.ref) == len(alt) == 1 else "non_snv"
                        variants[f"{label}_{variant}"] += 1
                        if covered(intervals, chrom, v.pos, v.ref):
                            captured[label] += 1
                            captured_types[f"{label}_{variant}"] += 1
            if expected or tally != Counter(row["class_counts"]):
                raise ValueError(f"Incomplete indexed truth for {donor}")
            counts.update(tally)
        omitted = sum(row["omitted_reference"] for row in doc["samples"])
        if counts != doc["class_counts"] or omitted != doc["omitted_reference"]:
            raise ValueError(f"Split totals differ for {role}")
        summary[role] = {
            "donors": n,
            "variants": counts,
            "types": variants,
            "inside_capture": captured,
            "inside_capture_types": captured_types,
            "omitted_reference": omitted,
            "withheld_supplement": sum(
                row["withheld_supplement"] for row in doc["samples"]
            ),
            "rna_records": rna_records,
            "rna_normalized": normalized,
        }
    dna = json.loads((output / "dna_only/manifest.json").read_text())
    inputs = Path(dna["source"])
    sha256(inputs, EXPANDED_SHA)
    parts = json.loads(inputs.read_text())["parts"]
    if (
        set(dna["parts"]) != set(parts) - {"Low", "Indel"}
        or dna["train_order"] != DNA_ORDER
        or {k for k, v in dna["parts"].items() if v["split"] == "train"}
        != set(DNA_ORDER)
    ):
        raise ValueError("Unexpected DNA cohort")
    for tag, part in dna["parts"].items():
        for discovery in part["discovery"]:
            sha256(output / discovery["bed"], discovery["bed_sha256"])
            truth = output / discovery["truth_vcf"]
            sha256(truth, discovery["truth_vcf_sha256"])
            sha256(Path(str(truth) + ".tbi"), discovery["truth_tbi_sha256"])
            with pysam.VariantFile(str(truth)) as vcf:
                classes = Counter(v.info["DS_LABEL"].capitalize() for v in vcf.fetch())
            if classes != discovery["class_counts"]:
                raise ValueError(f"Incomplete DNA truth for {tag}")
        with (
            np.load(inputs.parent / f"{tag}.npz") as original,
            gzip.open(output / part["roster"], "rt") as f,
        ):
            next(f)
            for line, donor, key, label in zip(
                f, original["donor"], original["keys"], original["label"], strict=True
            ):
                if line.rstrip("\n") != f"{donor}\t{key}\t{LABELS[label]}":
                    raise ValueError(f"DNA identity mismatch for {tag}")
    if dna["train_counts"] != {
        "Reference": 1227283,
        "Germline": 122478,
        "Somatic": 10687,
    }:
        raise ValueError("Unexpected DNA distribution")
    summary["dna_train"] = dna["train_counts"]
    summary["dna_panels"] = sum(len(p["discovery"]) for p in dna["parts"].values())
    summary["dna_valid"] = {
        tag: part["class_counts"]
        for tag, part in dna["parts"].items()
        if part["split"] == "valid"
    }
    stats = output / "statistics.json"
    if stats.exists() and json.loads(stats.read_text()) != summary:
        raise ValueError("Statistics differ from readback")
    return summary


def prepare(datasets, artifacts, bed, output):
    if output.exists():
        raise FileExistsError(output)
    reference = (
        datasets / "references/gatk38/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"
    )
    sha256(reference, FASTA_SHA)
    sha256(Path(str(reference) + ".fai"), FAI_SHA)
    sha256(bed, CAPTURE_SHA)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".inputs-") as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        with pysam.FastaFile(str(reference)) as fasta:
            for split, chroms in (("train", TRAIN), ("valid", VALID)):
                doc = seq2neo(datasets, stage, split, fasta)
                territory = stage / f"seq2neo/{split}.bed"
                with bed.open() as f, territory.open("w") as dest:
                    for line in f:
                        if line.split("\t", 1)[0] in chroms:
                            dest.write(line)
                doc["capture_bed"] = str(territory.relative_to(stage))
                save(stage / f"seq2neo/{split}.json", doc)
        save(stage / "dna_only/manifest.json", dna_only(artifacts, stage))
        save(stage / "r16_metrics.json", metrics(artifacts))
        save(
            stage / "INDEX.json",
            {
                "version": "model-inputs-v4",
                "assembly": "GRCh38",
                "reference": str(reference),
                "reference_sha256": FASTA_SHA,
                "fai_sha256": FAI_SHA,
                "capture_source": str(bed),
                "capture_sha256": CAPTURE_SHA,
                "dna_only": "dna_only/manifest.json",
                "dna_source": "R15 expanded as used in R16, CVC 99493d9d",
                "seq2neo": {
                    "train": "seq2neo/train.json",
                    "valid": "seq2neo/valid.json",
                },
                "seq2neo_version": "seq2neo_v6_primary_variants",
                "seq2neo_status": "Development pseudo-labels only. Validation is report-only. Calibration HOLD.",
                "reference_policy": "CVC discovery_absence is provisional. Require exact reviewed Reference support and mask occupied sites.",
                "generator_sha256": sha256(Path(__file__)),
                "sha256": {
                    str(p.relative_to(stage)): sha256(p)
                    for p in sorted(stage.rglob("*"))
                    if p.is_file()
                },
            },
        )
        summary = verify(stage)
        save(stage / "statistics.json", summary)
        index = json.loads((stage / "INDEX.json").read_text())
        index["sha256"]["statistics.json"] = sha256(stage / "statistics.json")
        save(stage / "INDEX.json", index)
        print(json.dumps(summary), flush=True)
        stage.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--datasets", type=Path)
    parser.add_argument("--artifacts", type=Path)
    parser.add_argument("--capture", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        print(json.dumps(verify(args.output)))
    elif args.datasets and args.artifacts and args.capture:
        prepare(
            args.datasets.resolve(),
            args.artifacts.resolve(),
            args.capture.resolve(),
            args.output,
        )
    else:
        parser.error("Supply --datasets, --artifacts and --capture or use --verify")
