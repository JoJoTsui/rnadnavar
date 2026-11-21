#!/usr/bin/env python3
"""Replay the v3.5 WES ALT2 screen on released diagnostic evidence."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import platform
import re
import tempfile
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

ANNOTATED = "precap_native_alt2.annotated.tsv.gz"
CANDIDATES = "candidate_keys.tsv.gz"
INPUT_MANIFEST = Path(__file__).resolve().parents[1] / "config/wes_alt2_inventory_inputs.json"
KEY = ("sample_id", "CHROM", "POS", "REF", "ALT")
PRECAP_KEY = tuple(field.lower() for field in KEY)
ANNOTATED_FIELDS = (*PRECAP_KEY, "precap_td_depth", "precap_td_alt", "precap_td_vaf",
                    "precap_nd_depth", "precap_nd_alt", "normal_evidence_tier", "rna_state",
                    "gnomad_af", "cosmic_count")
CANDIDATE_FIELDS = (*KEY, "variant_type", "td_alt")
DERIVED_FIELDS = ("project_id", "depth_band", "stratum", "screen_eligibility",
                  "candidate_membership", "candidate_td_alt", "alt_agreement", "admission")
TRAIN = tuple(f"chr{i}" for i in range(2, 21))
DEPTH_BANDS = ("le16", "17_19", "20_39", "ge40")
METRICS = ("rows", "exact_match", "known_miss", "unknown", "both_alt2", "discordant")
VIEWS = {"primary": "inventory.tsv.gz", "normal_uninformative": "normal_uninformative.tsv.gz"}
MIN_PRIMARY_DEPTH = 20
MAX_PRIMARY_DEPTH = 39
MIN_PRIMARY_VAF_EXCLUSIVE = 0.05
MAX_PRIMARY_VAF = 0.12
MIN_NORMAL_DEPTH = 20
MAX_GNOMAD_AF = 0.001
COSMIC_VETO_COUNT = 5


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def bind(path, expected):
    actual = sha256(path)
    if actual != expected:
        raise ValueError(f"{path}: SHA-256 mismatch")
    return {"path": str(path), "sha256": actual}


def bound_inputs(args, manifest):
    if manifest["schema"] != "wes_alt2_inventory_inputs.v1" or manifest["reference_build"] != "GRCh38":
        raise ValueError("expected a v1 replay manifest bound to GRCh38")
    reference_sha = manifest["reference_sha256"]
    if not re.fullmatch(r"[0-9a-f]{64}", reference_sha):
        raise ValueError("invalid reference FASTA SHA-256")
    provenance_path = args.trial_root / "provenance.json"
    provenance = bind(provenance_path, manifest["provenance_sha256"])
    declaration = json.loads(provenance_path.read_text())
    if declaration["reference_fasta"]["sha256"] != reference_sha:
        raise ValueError("candidate release reference digest differs from declared GRCh38 digest")

    pools = {}
    pool_inputs = {}
    for name in ("train_pool", "reserved"):
        path = args.release_root / f"{name}.review.json"
        pool_inputs[name] = bind(path, manifest["pool_sha256"][name])
        pool = json.loads(path.read_text())
        ids = {row["sample_id"] for row in pool["samples"] if row["sample_pool"] == name}
        if pool["schema_version"] != 1 or len(ids) != len(pool["samples"]):
            raise ValueError(f"{path}: inconsistent or duplicate sample pool declarations")
        pools[name] = ids

    ids = [sample["sample_id"] for sample in manifest["samples"]]
    if not ids or len(ids) != len(set(ids)) or any(
        not re.fullmatch(r"PRJNA[0-9]+_[0-9]+", sample) for sample in ids
    ):
        raise ValueError("manifest requires unique canonical trial sample IDs")
    if set(ids) - pools["train_pool"] or set(ids) & pools["reserved"]:
        raise ValueError("a declared trial sample is outside the released training pool")
    measured = {sample["sample_id"] for sample in manifest["samples"] if sample["candidate_sha256"] is not None}
    if measured != set(declaration["trial_samples"]):
        raise ValueError("candidate release samples differ from the manifest's measured streams")

    samples = {}
    listing = []
    for sample in manifest["samples"]:
        sample_id = sample["sample_id"]
        directory = args.trial_root / "candidates" / sample_id
        files = {ANNOTATED: sample["annotated_sha256"], CANDIDATES: sample["candidate_sha256"]}
        samples[sample_id] = {}
        for name, expected in sorted(files.items()):
            samples[sample_id][name] = None
            if expected is not None:
                samples[sample_id][name] = bind(directory / name, expected)
                listing.append(f"{expected}  {sample_id}/{name}\n")
    listing_sha = hashlib.sha256("".join(listing).encode()).hexdigest()
    if manifest.get("input_listing_sha256", listing_sha) != listing_sha:
        raise ValueError("trial input listing differs from the published checksum")
    return {
        "candidate_provenance": provenance,
        "sample_pools": pool_inputs,
        "samples": samples,
        "trial_input_listing_sha256": listing_sha,
    }


def tsv_reader(stream, required, path):
    reader = csv.DictReader(stream, delimiter="\t")
    fields = reader.fieldnames or []
    if len(fields) != len(set(fields)) or set(required) - set(fields):
        raise ValueError(f"{path}: missing or duplicate TSV columns")
    return reader


def allele_key(row, fields, sample, path):
    sid, chrom, pos, ref, alt = (row[field] for field in fields)
    if sid != sample:
        raise ValueError(f"{path}: row has a sample identity other than {sample}")
    if not chrom.startswith("chr") or not pos.isascii() or not pos.isdecimal() or int(pos) < 1:
        raise ValueError(f"{path}: expected a chr-prefixed contig and positive 1-based POS")
    if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt:
        raise ValueError(f"{path}: expected a canonical biallelic SNV")
    return sid, chrom, int(pos), ref, alt


def screen(row):
    if not row["precap_td_alt"] or int(row["precap_td_alt"]) != 2 or not row["precap_td_vaf"]:
        return None
    vaf = float(row["precap_td_vaf"])
    depth = int(row["precap_td_depth"])
    if depth < 2 or not math.isfinite(vaf) or not 0 < vaf <= 1:
        raise ValueError("invalid precap tumor depth or VAF for ALT2")
    if row["rna_state"] == "rna_observed_alt":
        return None
    tier = row["normal_evidence_tier"]
    if tier in ("normal_supportive", "normal_weak"):
        view = "primary"
    elif tier == "normal_uninformative":
        view = tier
    else:
        return None
    normal_depth = int(row["precap_nd_depth"])
    if (int(row["precap_nd_alt"]) != 0 or normal_depth < 0
            or (normal_depth >= MIN_NORMAL_DEPTH) != (view == "primary")):
        raise ValueError("precap normal tier disagrees with normal depth or ALT")
    # The source tier includes DP=0, which is outside the v3.5 sensitivity view.
    if normal_depth == 0:
        return None
    if row["gnomad_af"] and float(row["gnomad_af"]) > MAX_GNOMAD_AF:
        return None
    if row["cosmic_count"] and int(row["cosmic_count"]) >= COSMIC_VETO_COUNT:
        return None
    band = next((band for upper, band in zip((16, 19, 39), DEPTH_BANDS) if depth <= upper), "ge40")
    primary_stratum = (MIN_PRIMARY_VAF_EXCLUSIVE < vaf <= MAX_PRIMARY_VAF
                       and MIN_PRIMARY_DEPTH <= depth <= MAX_PRIMARY_DEPTH)
    stratum = "EVO_ALT2_5_12" if primary_stratum else "EVO_ALT2_secondary"
    return view, band, stratum


def candidate_alt_counts(path, sample, selected):
    counts = {}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        for row in tsv_reader(stream, CANDIDATE_FIELDS, path):
            if row["sample_id"] != sample:
                raise ValueError(f"{path}: row has a sample identity other than {sample}")
            if row["variant_type"] == "INDEL":
                continue
            if row["variant_type"] != "SNV":
                raise ValueError(f"{path}: unexpected candidate variant type")
            key = allele_key(row, KEY, sample, path)
            if key not in selected:
                continue
            count = int(row["td_alt"])
            if count < 0 or key in counts:
                raise ValueError(f"{path}: negative candidate ALT count or duplicate selected key")
            counts[key] = count
    return counts


def summarize(bands):
    total = Counter()
    for counts in bands.values():
        total.update(counts)
    return {
        "total": {metric: total[metric] for metric in METRICS},
        "by_depth": {band: {metric: bands[band][metric] for metric in METRICS} for band in DEPTH_BANDS},
    }


def depth_counts():
    return {band: Counter() for band in DEPTH_BANDS}


def replay(stage, inputs):
    totals = {view: depth_counts() for view in VIEWS}
    per_sample = {view: {} for view in VIEWS}
    per_project = {view: {} for view in VIEWS}
    columns = None
    with ExitStack() as stack:
        writers = {}
        for view, name in VIEWS.items():
            raw = stack.enter_context((stage / name).open("wb"))
            compressed = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
            stream = stack.enter_context(io.TextIOWrapper(compressed, encoding="utf-8", newline=""))
            writers[view] = csv.writer(stream, delimiter="\t", lineterminator="\n")
        for sample, files in inputs["samples"].items():
            project = sample.rpartition("_")[0]
            path = Path(files[ANNOTATED]["path"])
            selected = {}
            with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
                reader = tsv_reader(stream, ANNOTATED_FIELDS, path)
                precap_columns = [name for name in reader.fieldnames if name not in PRECAP_KEY]
                if columns is None:
                    columns = precap_columns
                    for writer in writers.values():
                        writer.writerow((*KEY, *DERIVED_FIELDS, *columns))
                elif columns != precap_columns:
                    raise ValueError(f"{path}: inconsistent precap export columns")
                for row in reader:
                    key = allele_key(row, PRECAP_KEY, sample, path)
                    if key[1] not in TRAIN:
                        continue
                    result = screen(row)
                    if result is not None:
                        if key in selected:
                            raise ValueError(f"{path}: duplicate screened allele key")
                        selected[key] = (*result, [row[column] for column in columns])

            candidate = files[CANDIDATES]
            matches = candidate_alt_counts(Path(candidate["path"]), sample, selected) if candidate else {}
            for view in VIEWS:
                per_sample[view][sample] = depth_counts()
                per_project[view].setdefault(project, depth_counts())

            for key, (view, band, stratum, values) in selected.items():
                alt_count = matches.get(key)
                if alt_count is not None:
                    membership = "exact_match"
                    agreement = "both_alt2" if alt_count == 2 else "discordant"
                else:
                    membership = "known_miss" if candidate else "unknown"
                    agreement = "unmeasured"
                writers[view].writerow((*key, project, band, stratum, view,
                                        membership, alt_count, agreement, "unassessed", *values))
                for group in (totals[view], per_sample[view][sample], per_project[view][project]):
                    group[band].update(("rows", membership, agreement))

    return {
        "schema": "wes_alt2_inventory_summary.v1",
        **{
            view: {
                **summarize(totals[view]),
                "by_sample": {name: summarize(bands) for name, bands in per_sample[view].items()},
                "by_project": {name: summarize(bands) for name, bands in per_project[view].items()},
            }
            for view in VIEWS
        },
    }


def run(args):
    outdir = args.outdir
    if outdir.exists() or outdir.is_symlink() or any(
        outdir.is_relative_to(root) for root in (args.trial_root, args.release_root)
    ):
        raise ValueError("provide a fresh output root outside the released input roots")
    manifest = json.loads(args.manifest.read_text())
    inputs = bound_inputs(args, manifest)
    with tempfile.TemporaryDirectory(dir=outdir.parent, prefix=f".{outdir.name}.") as staging:
        stage = Path(staging) / "replay"
        stage.mkdir()
        summary = replay(stage, inputs)
        primary = summary["primary"]
        reconciliation = {
            "screened_rows": primary["total"]["rows"],
            "both_alt2": primary["total"]["both_alt2"],
            "both_alt2_below_dp20": sum(primary["by_depth"][band]["both_alt2"] for band in DEPTH_BANDS[:2]),
        }
        if reconciliation != manifest["expected"]:
            raise ValueError(f"reconciliation failed: observed {reconciliation}, expected {manifest['expected']}")
        summary_path = stage / "summary.json"
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        receipt = {
            "schema": "wes_alt2_inventory_receipt.v1",
            "reconciliation": reconciliation,
            "environment": {"python": platform.python_version(), "implementation": platform.python_implementation()},
            "reference": {"build": "GRCh38", "fasta_sha256": manifest["reference_sha256"],
                          "binding": "published candidate provenance and pinned trial export checksums"},
            "train_contigs": TRAIN,
            "key": {"fields": KEY, "pos_basis": "VCF 1-based"},
            "policy": {
                "id": "dataset-preparation-v3.5",
                "precap_tumor_alt": 2,
                "primary_stratum_depth_inclusive": [MIN_PRIMARY_DEPTH, MAX_PRIMARY_DEPTH],
                "primary_stratum_vaf_exclusive_min": MIN_PRIMARY_VAF_EXCLUSIVE,
                "primary_stratum_vaf_inclusive_max": MAX_PRIMARY_VAF,
                "primary_screen_min_normal_depth": MIN_NORMAL_DEPTH,
                "sensitivity_normal_depth_inclusive": [1, MIN_NORMAL_DEPTH - 1],
                "normal_alt": 0,
                "rna_excluded_state": "rna_observed_alt",
                "gnomad_max_af": MAX_GNOMAD_AF,
                "cosmic_veto_min_count": COSMIC_VETO_COUNT,
            },
            "manifest_sha256": sha256(args.manifest),
            "implementation_sha256": sha256(Path(__file__)),
            "inputs": inputs,
            "outputs": {
                **{name: {"rows": summary[view]["total"]["rows"], "sha256": sha256(stage / name)}
                   for view, name in VIEWS.items()},
                "summary.json": {"sha256": sha256(summary_path)},
            },
        }
        (stage / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        os.rename(stage, outdir)
    print(json.dumps(reconciliation))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trial-root", required=True, type=Path)
    parser.add_argument("--release-root", required=True, type=Path,
                        help="release directory containing train_pool.review.json and reserved.review.json")
    parser.add_argument("--manifest", type=Path, default=INPUT_MANIFEST,
                        help="checksum-bound input manifest (default: published five-sample replay)")
    parser.add_argument("--outdir", required=True, type=Path, help="fresh directory with an existing parent")
    args = parser.parse_args()
    for name, value in vars(args).items():
        setattr(args, name, value.resolve())
    try:
        run(args)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
