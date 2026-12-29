"""Build whole-chromosome CASTLE and full eligible Seq2Neo inputs, independent of experiment panels."""

import argparse
import importlib
import json
import re
import sys
import tempfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import chain
from pathlib import Path

import pysam

from scripts.evosomatic_formal_roster import cohort
from scripts.evosomatic_inputs import (
    CAPTURE_SHA,
    FAI_SHA,
    FASTA_SHA,
    LABELS,
    PRIMARY,
    TRAIN,
    VALID,
    capture_intervals,
    covered,
    save,
    seq2neo,
    sha256,
)

VERSION = "model-inputs-v5"
LINES = ("H1437", "H2009", "HCC1937", "HCC1954")
CASTLE = "training/public-prep-v3/castle/dataset.json"
ORIGINAL = "model-inputs-v2/development/castle_dna_candidates_formal_v1_manifest.json"
CASTLE_POLICY = "model-inputs-v2/development/castle_dna_formal_training_rules_v1.json"
PUBLIC_HASHES = "artifacts/public-prep-v3/SHA256SUMS"
MASK_HASHES = "artifacts/castle-wgs-v2/SHA256SUMS"
BENCHMARKS = "model-inputs-v2/benchmark/inputs.json"
PINS = {
    CASTLE: "8cb15af3a749ce0767e3a758a04d3ce346046f79c8f147e45db69cce886ca7b6",
    ORIGINAL: "1982ec16384f8c0a9392b3ba56599fe19548f15f27084907933b5241c6468c48",
    CASTLE_POLICY: "afb086860a4242be30d03527d5b4b58a88d218ab2580109d4c9ac292fb836b99",
    PUBLIC_HASHES: "81bc62d4a5983f10821f79f06f82b34d88dfefc51eaa40d697846b8bddfbe6a6",
    MASK_HASHES: "b9356cc2075a3ce9a1d8ef7186a772a9fdab0be2b343bd99ac69c1e959a3e0c6",
    BENCHMARKS: "30de55ffac1a94457284b043feb42296992b0acc5b206f2c46e07c385cf88c6c",
}
RULES = {
    "labels": "328d3d56ef90f6b52a345584ef653f55ebca35981ef93b4dbde48616f92ded7c",
    "prepare": "a41dd7f0e252461c513d3671a33ed8ea8977a5a835ae3aaa1919dc243634c878",
    "control": "fb1b8aee3bf6109c4174ab233644b1ed77ceeaf4ca9396bc22d61dc7a1360f37",
    "stage": "5aefba6ca2f852d362e3b7c78aba821fc7c1f78d4846e433595922d4ecd50234",
}


def read(path):
    return json.loads(path.read_text())


def castle_rules(datasets):
    """Reuse the release's exact repeat normalization and protected-haplotype rules."""
    folder = (datasets / "model-inputs-v2/ops/castle_formal_v1").resolve()
    for name, digest in RULES.items():
        sha256(folder / f"{name}.py", digest)
    sys.path.insert(0, str(folder))
    try:
        module = importlib.import_module("prepare")
        for name in RULES:
            if (
                Path(sys.modules[name].__file__ or "").resolve()
                != folder / f"{name}.py"
            ):
                raise ValueError(f"Unexpected CASTLE module {name}")
    finally:
        sys.path.pop(0)
    return module


def check_sources(datasets):
    for path, digest in PINS.items():
        sha256(datasets / path, digest)
    spec = read(datasets / CASTLE)
    original = read(datasets / ORIGINAL)
    if (
        spec["chromosomes"] != list(range(2, 21))
        or original["reference_sha256"] != FASTA_SHA
        or not original["formal_training_allowed"]
        or original["demo_only"]
        or [s["line"] for s in spec["samples"]] != list(LINES)
    ):
        raise ValueError("Unexpected full CASTLE source")
    public = [
        f"castle/{line}.{name}"
        for line in LINES
        for name in ("genome.tsv.gz", "genome.tsv.gz.tbi", "ambiguous.bed")
    ]
    public.extend(f"review/{line}.{c}.json" for line in LINES for c in TRAIN)
    masks = [
        f"{line}{end}"
        for line in LINES
        for end in (
            ".mask.bed",
            ".excluded.bed",
            "_DeepSomatic_multicancer-model.vcf.gz",
            "_DeepSomatic_multicancer-model.vcf.gz.tbi",
        )
    ]
    for index, paths in ((PUBLIC_HASHES, public), (MASK_HASHES, masks)):
        root = (datasets / index).parent
        pins = {
            p: d
            for d, p in (
                r.split(maxsplit=1) for r in (datasets / index).read_text().splitlines()
            )
        }
        for rel in paths:
            sha256(root / rel, pins[rel])
            if index == PUBLIC_HASHES and not (root / rel).samefile(
                datasets / "training/public-prep-v3" / rel
            ):
                sha256(datasets / "training/public-prep-v3" / rel, pins[rel])
    return spec, original


def write_mask(path, chrom, mask):
    with pysam.BGZFile(str(path), "w", index=None) as f:
        for span in re.finditer(b"\1+", mask):
            f.write(f"{chrom}\t{span.start()}\t{span.end()}\n".encode())
    pysam.tabix_index(str(path), preset="bed")


def write_castle_panel(folder, chrom, discovery, truth):
    """Keep discovery independent of the two downstream label masks."""
    bed = folder / "discovery.bed"
    with bed.open("w") as f:
        # Source masks are disjoint but can be out of genomic order.
        for left, right in sorted(discovery):
            f.write(f"{chrom}\t{left}\t{right}\n")
    reference = folder / "reference.bed.gz"
    confident = folder / "confident.bed.gz"
    write_mask(reference, chrom, truth.mask)
    # States in the pinned Truth class are 0 excluded, 1 clear, 2 protected.
    safe = truth.mask.replace(b"\2", b"\0")
    vcf = folder / "truth.vcf.gz"
    counts = Counter()
    kinds = Counter()
    with pysam.BGZFile(str(vcf), "w", index=None) as f:
        f.write(
            (
                "##fileformat=VCFv4.2\n##reference=GRCh38\n##source=CASTLE_provisional\n"
                f"##contig=<ID={chrom},length={len(truth.seq)}>\n"
                '##INFO=<ID=DS_LABEL,Number=1,Type=String,Description="Provisional CASTLE class">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            ).encode()
        )
        for key, number in sorted(truth.variants.items()):
            if number not in (1, 2) or key.alt == ".":
                raise ValueError("A variant VCF cannot seed Reference")
            label = LABELS[number]
            counts[label] += 1
            kinds[
                label + ("_snv" if len(key.ref) == len(key.alt) == 1 else "_non_snv")
            ] += 1
            safe[key.pos : key.pos + len(key.ref)] = b"\1" * len(key.ref)
            f.write(
                f"{chrom}\t{key.pos + 1}\t.\t{key.ref}\t{key.alt}\t.\tPASS\tDS_LABEL={label.lower()}\n".encode()
            )
    pysam.tabix_index(str(vcf), preset="vcf")
    write_mask(confident, chrom, safe)
    return {
        "chrom": chrom,
        "bed": bed.name,
        "truth_vcf": vcf.name,
        "truth_vcf_sha256": sha256(vcf),
        "reference_bed": reference.name,
        "confident_bed": confident.name,
        "discovery_bases": sum(b - a for a, b in discovery),
        "reference_bases": truth.mask.count(1),
        "confident_bases": safe.count(1),
        "class_counts": dict(counts),
        "types": dict(kinds),
    }


def castle_panel(rules, datasets, folder, line, chrom, seq):
    package = datasets / "training/public-prep-v3"
    masks = datasets / "artifacts/castle-wgs-v2"
    discovery = list(rules.intervals(masks / f"{line}.mask.bed", chrom))
    review = read(package / f"review/{line}.{chrom}.json")["rows"]
    blocked = chain(
        rules.intervals(package / f"castle/{line}.ambiguous.bed", chrom),
        (rules.review_span(seq, chrom, r) for r in review),
        (r.span() for r in re.finditer("[^ACGT]+", seq)),
    )
    uncertain = chain(
        rules.intervals(masks / f"{line}.excluded.bed", chrom),
        rules.protect_calls(
            masks / f"{line}_DeepSomatic_multicancer-model.vcf.gz", chrom, seq
        ),
    )
    original = Counter()

    def variants():
        with pysam.TabixFile(str(package / f"castle/{line}.genome.tsv.gz")) as src:
            for r in src.fetch(chrom):
                c, p, stop, ref, alt, label = r.split("\t")
                if chrom != c or int(stop) != int(p) + len(ref):
                    raise ValueError("Invalid CASTLE source span")
                original[label] += 1
                yield rules.Allele(int(p), ref, alt), rules.Label[label.upper()]

    truth = rules.Truth(seq, discovery, blocked, uncertain, variants())
    folder.mkdir(parents=True)
    panel = write_castle_panel(folder, chrom, discovery, truth)
    panel.update(source_counts=dict(original), review_sites=len(review))
    return panel


def castle_chromosome(job):
    datasets, folder, ref, chrom = job
    rules = castle_rules(datasets)
    with pysam.FastaFile(str(ref)) as fa:
        seq = fa.fetch(chrom).upper()
    result = {
        line: castle_panel(rules, datasets, folder / line / chrom, line, chrom, seq)
        for line in LINES
    }
    print(
        chrom,
        "CASTLE alleles",
        sum(sum(p["class_counts"].values()) for p in result.values()),
        flush=True,
    )
    return result


def castle(datasets, stage, ref, workers):
    spec, legacy = check_sources(datasets)
    folder = stage / "castle"
    jobs = [(datasets, folder, ref, c) for c in TRAIN]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(castle_chromosome, jobs))
    lines = {}
    for fold, (sample, baseline) in enumerate(
        zip(spec["samples"], legacy["samples"], strict=True)
    ):
        line = sample["line"]
        if (
            baseline["line"] != line
            or baseline["validation_fold"] != fold
            or sample["rna"] is not None
        ):
            raise ValueError("CASTLE donor or fold changed")
        panels = [r[line] for r in results]
        raw = Counter()
        for panel in panels:
            raw.update(panel["source_counts"])
        genome = sample["genome"]["counts"]
        if raw != {l: genome[l + "_SNV"] + genome[l + "_INDEL"] for l in LABELS[1:]}:
            raise ValueError(f"Incomplete CASTLE source {line}")
        alignments = {}
        for role in ("normal", "tumor"):
            b = sample[role]
            bam, bai = Path(b["bam"]["path"]), Path(b["index"]["path"])
            if not bam.samefile(baseline[role + "_dna"]):
                raise ValueError(f"Wrong {line} {role} alignment")
            alignments[role + "_dna"] = {
                "bam": str(bam),
                "bai": str(bai),
                "bam_bytes": bam.stat().st_size,
                "bam_md5": b["bam"]["md5"],
                "bai_md5": b["index"]["md5"],
                "bai_sha256": sha256(bai),
            }
        lines[line] = {
            "validation_fold": fold,
            "sample_id": line,
            "rna_status": "absent",
            "alignments": alignments,
            "panels": panels,
        }
    if sum(p["review_sites"] for r in results for p in r.values()) != 3708:
        raise ValueError("Incomplete review exclusions")
    save(
        folder / "manifest.json",
        {
            "source_sha256": PINS,
            "rules_sha256": RULES,
            "lines": lines,
            "chromosomes": TRAIN,
            "labels": "provisional",
            "split": "leave_one_line_out",
            "legacy_candidate_counts": legacy["totals"],
            "paths": "Panel files are relative to castle/<line>/<chrom>/.",
        },
    )


def build_seq2neo_evidence(primary, out, intervals):
    """A BED with REF and ALT restricts negatives after discovery. It never seeds CVC."""
    occupied = set()
    with pysam.TabixFile(str(primary)) as tabix:
        for line in tabix.fetch():
            c, p, _, ref, _, _, label, _ = line.split("\t")
            if label in LABELS[1:]:
                occupied.update(
                    (c, i) for i in range(int(p) - 1, int(p) - 1 + len(ref))
                )
        counts = {"outside_capture": 0, "positive_overlap": 0, "eligible": 0}
        with pysam.BGZFile(str(out), "w", index=None) as dest:
            for line in tabix.fetch():
                c, p, _, ref, alt, _, label, meta = line.split("\t")
                if label != "Reference":
                    continue
                if (
                    set(meta.split(";")) != PRIMARY
                    or len(ref) != 1
                    or len(alt) != 1
                    or ref == alt
                    or set(ref + alt) - set("ACGT")
                ):
                    raise ValueError(
                        "Expected reviewed primary SNV for Seq2Neo negative evidence"
                    )
                start = int(p) - 1
                if not covered(intervals, c, int(p), ref):
                    counts["outside_capture"] += 1
                elif (c, start) in occupied:
                    counts["positive_overlap"] += 1
                else:
                    dest.write(f"{c}\t{start}\t{p}\t{ref}\t{alt}\n".encode())
                    counts["eligible"] += 1
    pysam.tabix_index(str(out), preset="bed")
    return counts


def capture_truth(source, target, intervals):
    """Keep only fully captured positive records, including their original review status."""
    counts = Counter()
    with (
        pysam.TabixFile(str(source)) as rows,
        pysam.BGZFile(str(target), "w", index=None) as out,
    ):
        for header in rows.header:
            out.write((header + "\n").encode())
        for line in rows.fetch():
            chrom, pos, _, ref, _, _, _, info = line.split("\t")
            if covered(intervals, chrom, int(pos), ref):
                label = info.split(";", 1)[0].removeprefix("DS_LABEL=").capitalize()
                if label not in LABELS[1:]:
                    raise ValueError("Unexpected Seq2Neo variant class")
                counts[label] += 1
                out.write((line + "\n").encode())
    pysam.tabix_index(str(target), preset="vcf")
    return dict(counts)


def mixed(datasets, stage, ref, bed):
    base = stage / "seq2neo"
    base.mkdir()
    save(base / "cohort.json", cohort(datasets))
    with tempfile.TemporaryDirectory(dir=stage) as tmp, pysam.FastaFile(str(ref)) as fa:
        for split, chroms in (("train", TRAIN), ("valid", VALID)):
            doc = seq2neo(datasets, Path(tmp), split, fa)
            (base / split).mkdir()
            territory = base / f"{split}.bed"
            with bed.open() as f, territory.open("w") as out:
                for line in f:
                    if line.split("\t", 1)[0] in chroms:
                        out.write(line)
            intervals = capture_intervals(territory)
            if set(intervals) != set(chroms):
                raise ValueError("Capture does not match split")
            doc["capture_bed"] = str(territory.relative_to(stage))
            totals = Counter()
            for row in doc["samples"]:
                truth = stage / row["truth_vcf"]
                row["source_class_counts"] = row["class_counts"]
                row["class_counts"] = capture_truth(
                    Path(tmp) / row["truth_vcf"], truth, intervals
                )
                totals.update(row["class_counts"])
                row["truth_vcf_sha256"] = sha256(truth)
                row["truth_tbi_sha256"] = sha256(Path(str(truth) + ".tbi"))
                evidence = truth.with_name(row["sample_id"] + ".evidence.bed.gz")
                row["reference_bed"] = str(evidence.relative_to(stage))
                row["evidence_counts"] = build_seq2neo_evidence(
                    Path(row["primary_vcf"]), evidence, intervals
                )
                if sum(row["evidence_counts"].values()) != row["omitted_reference"]:
                    raise ValueError("Incomplete primary Reference evidence audit")
            doc["source_class_counts"] = doc["class_counts"]
            doc["class_counts"] = dict(totals)
            doc["use"] = (
                "retrospective_development" if split == "train" else "report_only"
            )
            doc["formal_fit_authorized"] = False
            save(base / f"{split}.json", doc)


def summarize(stage):
    lines = read(stage / "castle/manifest.json")["lines"]
    panels = [p for line in lines.values() for p in line["panels"]]
    dna = {
        key: sum((Counter(p[key]) for p in panels), Counter())
        for key in ("source_counts", "class_counts", "types")
    }
    dna.update(
        {
            key: sum(p[key] for p in panels)
            for key in (
                "review_sites",
                "discovery_bases",
                "reference_bases",
                "confident_bases",
            )
        }
    )
    summary = {"castle": {"lines": len(lines), "panels": len(panels), **dna}}
    for split in ("train", "valid"):
        doc = read(stage / f"seq2neo/{split}.json")
        rows = doc["samples"]
        d = {
            k: doc[k]
            for k in ("class_counts", "source_class_counts", "omitted_reference")
        }
        d.update(
            donors=len(rows),
            withheld_supplement=sum(r["withheld_supplement"] for r in rows),
            evidence_counts=sum(
                (Counter(r["evidence_counts"]) for r in rows), Counter()
            ),
        )
        summary[split] = d
    return summary


def prepare(datasets, bed, output, workers=1):
    if output.exists():
        raise FileExistsError(output)
    ref = datasets / "references/gatk38/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"
    sha256(ref, FASTA_SHA)
    sha256(Path(str(ref) + ".fai"), FAI_SHA)
    sha256(bed, CAPTURE_SHA)
    with tempfile.TemporaryDirectory(dir=output.parent) as work:
        stage = Path(work) / "dataset"
        stage.mkdir()
        castle(datasets, stage, ref, workers)
        mixed(datasets, stage, ref, bed)
        summary = summarize(stage)
        save(stage / "statistics.json", summary)
        save(
            stage / "INDEX.json",
            {
                "version": VERSION,
                "assembly": "GRCh38",
                "reference": str(ref),
                "reference_sha256": FASTA_SHA,
                "capture_source": str(bed),
                "capture_sha256": CAPTURE_SHA,
                "datasets": str(datasets),
                "castle": "castle/manifest.json",
                "seq2neo": {
                    "train": "seq2neo/train.json",
                    "valid": "seq2neo/valid.json",
                },
                "workflow_roles": "seq2neo/cohort.json",
                "statistics": "statistics.json",
                "evaluation_only": {
                    "manifest": str(datasets / BENCHMARKS),
                    "sha256": PINS[BENCHMARKS],
                    "panels": sorted(read(datasets / BENCHMARKS)),
                },
                "dna_policy": "CASTLE provisional labels. Leave one line out. Freeze protocol before an all-line fit.",
                "mixed_policy": "Primary-only retrospective development. No new formal fit approval. Validation report-only. Calibration HOLD.",
                "candidate_policy": "Variant-only truth. Discover Reference from DNA, then apply the cohort-specific evidence mask. No random ALT-dot rows.",
                "generator_sha256": {
                    name: sha256(Path(__file__).with_name(name))
                    for name in (
                        "evosomatic_formal.py",
                        "evosomatic_inputs.py",
                        "evosomatic_formal_roster.py",
                    )
                },
                "sha256": {
                    str(p.relative_to(stage)): sha256(p)
                    for p in sorted(stage.rglob("*"))
                    if p.is_file()
                },
            },
        )
        print(json.dumps(summary), flush=True)
        stage.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", type=Path)
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    prepare(
        args.datasets.resolve(),
        args.capture.resolve(),
        args.output.resolve(),
        args.workers,
    )
