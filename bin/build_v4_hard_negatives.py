"""Audit a v4 F2 training interval and export only independently adjudicated binary negatives."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

import assess_negative_label_evidence as gate
import export_variant_evidence as evidence
import pysam

ROOT = Path(__file__).resolve().parents[1]
SPLITS = ROOT / "examples/seq2neo/data/processed/sample_split.tsv"
REPRESENTATIVES = ROOT / "records/2026-12-08-evosomatic-dataset-subsets/51_sample_ids.txt"
IDENTITY = "rna_58s_patient_identity_20261103.json"
RESERVATION = "redesign_confirmation_reservation_20261104.json"
RULE = "uniform_caller_strata_v2"
RAW = {**evidence.SETTINGS, "min_mq": 0, "min_bq": 0}
MIN_DEPTH = 20


def training_group(sample, chrom, representatives, aliases, roles, pools, sealed):
    members = {sample} | {k for k, v in aliases.items() if v == sample}
    if sample not in representatives or sample in aliases or members & sealed:
        raise ValueError("Not an eligible v4 representative")
    if not re.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2]|[XYM])", chrom):
        raise ValueError("Unknown chromosome")
    for member in members:
        if roles.get(member) != "train" or evidence.split(pools.get(member), chrom) != "train":
            raise ValueError("Unknown or non-training patient, alias or chromosome")
    return sorted(members)


def eligible_sources(args, chrom, hashes):
    # Check group metadata before opening any sample-level evidence.
    fills = args.release / "group_fill_map.tsv"
    pinned = {
        args.records / IDENTITY: "1f69ff59f867554f7acef75ba0de44dbf1fea85119a66f694f9595f6e81c866f",
        args.records / RESERVATION: "876972288d9c5910734f89008d9eb7b91f7a3ee3e1e25088655650b330501298",
        fills: "b309bb32f73dc279490d766f254b9177aea5ca00848e1ec73a5abb043bf4d3b3",
        REPRESENTATIVES: "3bdb04f0e94f305858e9465a0d3d2e53130e78cd6d492cc09a73cc6ee555ee2a",
        SPLITS: "08776aa101ee79056d4c12869d3d5d4d8f8398c1404af6232e811225acc200df",
        args.handoff: "05602cf063e96e15d9c4c9485a854446c79d0d8d39c8fc68e9e7bf3664ac4cdc",
    }
    for path, expected in pinned.items():
        if evidence.sha256(path) != expected:
            raise ValueError(f"Unexpected cohort metadata: {path}")
        hashes[str(path)] = expected
    identity = json.loads((args.records / IDENTITY).read_text())
    roles = {row["sample_id"]: row["role"] for row in identity["samples"]}
    sealed = set(json.loads((args.records / RESERVATION).read_text())["reserved_patient_groups"])
    with SPLITS.open() as stream:
        pools = {r["sample_id"]: r["sample_pool"] for r in csv.DictReader(stream, delimiter="\t")}
    with fills.open() as stream:
        aliases = {r["alias"]: r["canonical"] for r in csv.DictReader(stream, delimiter="\t")}
    # The v4 subset record identifies a seventh pair absent from the six-row fill map.
    aliases["PRJNA298376_3812"] = "PRJNA298330_3812"
    group = training_group(
        args.sample, chrom, set(REPRESENTATIVES.read_text().split()), aliases, roles, pools, sealed
    )
    with args.handoff.open() as stream:
        (row,) = (r for r in csv.DictReader(stream, delimiter="\t") if r["sample_id"] == args.sample)
    normal_map = args.release / "dataset_v4/sample_normal_bam.tsv"
    hashes[str(normal_map)] = evidence.sha256(normal_map)
    with normal_map.open() as stream:
        (normal,) = (p for sid, p in csv.reader(stream, delimiter="\t") if sid == args.sample)
    if normal != row["bam_dn"]:
        raise ValueError("Matched normal differs from v4")
    return group, row


def removals(before, after, main, unified, qc):
    if main.keys() & before.keys() or unified != main | after:
        raise ValueError("Primary overlap or changed unified labels")
    if before.keys() != qc.keys():
        raise ValueError("Fragment QC does not cover the pre-F2 alleles exactly")
    removed = {k for k, label in before.items() if label == "Reference" and qc[k]["alt_fragments"] >= 2}
    if after != {k: v for k, v in before.items() if k not in removed}:
        raise ValueError("Observed supplement delta disagrees with F2")
    return sorted(removed)


def templates(reads, site):
    _, pos, ref, alt = site
    support = defaultdict(set)
    raw, mapped = set(), set()
    for read in reads:
        if not read.is_proper_pair or not read.query_name or not read.has_tag("RG"):
            continue
        obs = evidence.observation(read, pos - 1, ref, alt, RAW)
        if not obs:
            continue
        template = read.get_tag("RG"), read.query_name
        if obs[0] == "alt":
            raw.add(template)
        if obs[2] < evidence.SETTINGS["min_mq"]:
            continue
        if obs[0] == "alt":
            mapped.add(template)
        if obs[1] >= evidence.SETTINGS["min_bq"]:
            support[template].add(obs[0])
    counts = Counter(next(iter(s)) if len(s) == 1 else "other" for s in support.values())
    return {
        "ref": counts["ref"],
        "alt": counts["alt"],
        "other": counts["other"],
        "depth": len(support),
        "alt_before_quality": len(raw),
        "alt_after_mq": len(mapped),
    }


def reviews(report, assay_path, sample, pre_sha, candidates):
    if (
        report.get("schema") != "v4-independent-review-v1"
        or report.get("independent_paired_dna") is not True
        or report.get("assay_sha256") != evidence.sha256(assay_path)
        or report["assay_sha256"] == pre_sha
    ):
        raise ValueError("Require a hash-bound independent paired DNA review")
    assay = json.loads(assay_path.read_text())
    for source in (report, assay):
        if (
            source.get("sample_id") != sample
            or source.get("build") != "GRCh38"
            or source.get("purpose") != "training_only"
            or source.get("used_for_evaluation") is not False
        ):
            raise ValueError("Require training-only data for the specified donor and build")
    rows = gate.evidence_index(assay, pre_sha)
    if not rows.keys() <= candidates:
        raise ValueError("Unexpected assay allele or split")
    if any("class" in row and row["class"] != "Reference" for row in rows.values()):
        raise ValueError("Assay class differs from the pre-F2 Reference label")
    reviewed = {}
    for review in report["results"]:
        key = tuple(review["site"])
        if key not in rows or key in reviewed:
            raise ValueError("Unmatched or duplicate adjudication")
        row = rows[key]
        reviewed[key] = {
            "site": key,
            "decision": review["decision"],
            "context_review": review["context_review"],
            "normal": row["normal"],
            "tumor": row["tumor"],
        }
        if "context_review" in row:
            reviewed[key]["assay_context_review"] = row["context_review"]
    return reviewed


def decision(site, normal, tumor, review):
    if tumor["alt"] < 2:
        return "insufficient_tumor_templates"
    if min(tumor["depth"], normal["depth"]) < MIN_DEPTH:
        return "low_paired_depth"
    if normal["other"] or tumor["other"]:
        return "conflicting_templates"
    if not review:
        return "no_independent_review"
    label = {"confirmed_artifact": "Reference", "confirmed_germline": "Germline"}.get(review.get("decision"))
    if not label or review.get("context_review") != "clear":
        return "unresolved_review"
    if "assay_context_review" in review and review["assay_context_review"] != "clear":
        return "unresolved_biological_context"
    if label == "Reference" and normal["alt"]:
        return "normal_alt_conflict"
    if label == "Germline" and gate.assess(label, *site[2:], normal, tumor)[0] != "SUPPORTED":
        return "discordant_germline"
    status, why = gate.assess(label, *site[2:], review.get("normal"), review.get("tumor"))
    return "supported" if status == "SUPPORTED" else why


def read_labels(path, region, hashes, supplement=False):
    hashes[str(path)] = evidence.sha256(path)
    hashes[str(path) + ".tbi"] = evidence.sha256(str(path) + ".tbi")
    labels = {}
    with pysam.TabixFile(str(path)) as source:
        for line in source.fetch(*region):
            chrom, pos, _, ref, alts, _, label, info = line.split("\t")
            if not region[1] < int(pos) <= region[2]:
                continue
            if supplement and (
                "SUPPLEMENT_RULE=" + RULE not in info.split(";") or label not in {"Reference", "Germline"}
            ):
                raise ValueError("Unexpected v4 supplement")
            for alt in alts.split(","):
                site = chrom, int(pos), ref, alt
                if site in labels:
                    raise ValueError("Duplicate VCF allele")
                labels[site] = label
    return labels


def caller_strata(row, region, sites, hashes):
    result = defaultdict(list)
    for name in ("deepsomatic", "mutect2", "strelka"):
        path = row["caller_dna_" + name]
        hashes[path] = evidence.sha256(path)
        hashes[path + ".tbi"] = evidence.sha256(path + ".tbi")
        with pysam.VariantFile(path) as vcf:
            sample = "TUMOR" if name == "strelka" else row["patient_id"] + "DT"
            for rec in vcf.fetch(*region):
                for i, alt in enumerate(rec.alts or (), 1):
                    key = rec.chrom, rec.pos, rec.ref, alt
                    if key not in sites:
                        continue
                    data = dict(rec.samples[sample])
                    ad = data.get("AD") or ()
                    count = ad[i] if len(ad) > i else None
                    if name == "strelka":
                        count = (data.get(alt + "U") or [None])[0]
                    result[key].append(
                        {
                            "caller": name,
                            "filters": list(rec.filter),
                            "tumor_dp": data.get("DP"),
                            "tumor_alt": count,
                        }
                    )
    return result


def fragment_qc(path, region, before):
    qc = {}
    with gzip.open(path, "rt") as stream:
        for q in csv.DictReader(stream, delimiter="\t"):
            if q["chrom"] != region[0] or not region[1] < int(q["pos"]) <= region[2]:
                continue
            key = q["chrom"], int(q["pos"]), q["ref"], q["alt"]
            if key in qc or q["label"] != before.get(key):
                raise ValueError("Duplicate or mislabeled QC allele")
            qc[key] = {k: int(q[k]) for k in ("alt_fragments", "ref_fragments", "alt_reads", "ref_reads")}
            for allele in ("ref", "alt"):
                if not 0 <= qc[key][allele + "_fragments"] <= qc[key][allele + "_reads"]:
                    raise ValueError("Inconsistent read and fragment counts")
    return qc


def audit(args):
    match = re.fullmatch(r"(chr\w+):(\d+)-(\d+)", args.region)
    if not match:
        raise ValueError("Expected chrN:start-end")
    chrom, start, end = match.groups()
    region = chrom, int(start) - 1, int(end)
    if not 0 <= region[1] < region[2]:
        raise ValueError("Expected a 1-based closed interval")
    hashes = {
        str(p): evidence.sha256(p) for p in (Path(__file__), Path(evidence.__file__), Path(gate.__file__))
    }
    group, row = eligible_sources(args, chrom, hashes)
    v4 = args.release / "dataset_v4"
    sample = args.sample
    pre = v4 / "supplement_training" / f"{sample}.labels.vcf.gz"
    before = read_labels(pre, region, hashes, True)
    after = read_labels(v4 / "supplement_final" / pre.name, region, hashes, True)
    main = read_labels(args.release / "main" / f"{sample}.main.vcf.gz", region, hashes)
    unified = read_labels(v4 / "unified_training_final" / f"{sample}.unified.vcf.gz", region, hashes)
    fragment_file = args.release / "fragment_qc" / f"{sample}.tumor_dna.tsv.gz"
    hashes[str(fragment_file)] = evidence.sha256(fragment_file)
    qc = fragment_qc(fragment_file, region, before)
    removed = removals(before, after, main, unified, qc)
    snvs = {key for key in removed if evidence.allele_kind(*key[2:]) == "snv"}
    strata = caller_strata(row, region, snvs, hashes)
    independent = {}
    if bool(args.reviews) != bool(args.assay):
        raise ValueError("Supply --reviews and --assay together")
    if args.reviews:
        hashes[str(args.reviews)] = evidence.sha256(args.reviews)
        report = json.loads(args.reviews.read_text())
        independent = reviews(report, args.assay, sample, hashes[str(pre)], snvs)
        hashes[str(args.assay)] = report["assay_sha256"]

    rows, alignments = [], {}
    with ExitStack() as stack:
        hashes[str(args.fasta) + ".fai"] = evidence.sha256(str(args.fasta) + ".fai")
        fasta = stack.enter_context(pysam.FastaFile(str(args.fasta)))
        if fasta.get_reference_length("chr1") != 248956422 or region[2] > fasta.get_reference_length(chrom):
            raise ValueError("Expected a GRCh38 interval")
        sequence = fasta.fetch(*region).upper()
        bams, digests = {}, {}
        for role in ("dn", "dt"):
            path = Path(row["bam_" + role])
            index = Path(str(path) + ".bai")
            bam = stack.enter_context(
                pysam.AlignmentFile(str(path), index_filename=str(index), require_index=True)
            )
            if {rg["SM"] for rg in bam.header["RG"]} != {
                row["patient_id"] + role.upper()
            } or bam.get_reference_length(chrom) != fasta.get_reference_length(chrom):
                raise ValueError("Mismatched alignment sample or contig")
            bams[role], digests[role] = bam, hashlib.sha256(str(bam.header).encode())
            alignments[role] = {
                "path": str(path),
                "index_sha256": evidence.sha256(index),
                "older_index": index.stat().st_mtime_ns < path.stat().st_mtime_ns,
            }
        for site in removed:
            _, pos, ref, _ = site
            record = {
                "sample_id": sample,
                "source_group": group,
                "split": "train",
                "site": site,
                "origin": "supplement_training_F2_removed",
                "original_filter": before[site],
                "fragment_qc": qc[site],
                "independent_review": independent.get(site),
            }
            rows.append(record)
            if site not in snvs:
                record["stratum"] = "non_SNV"
                record["reason"] = "requires_haplotype_review"
                continue
            if sequence[pos - int(start)] != ref:
                raise ValueError("SNV reference mismatch")
            record["caller_evidence"] = strata[site]
            record["stratum"] = "SNV:unresolved"
            if len(strata[site]) == 1:
                caller = strata[site][0]
                if (
                    caller["filters"] == ["RefCall"]
                    and caller["tumor_alt"] == 2
                    and (caller["tumor_dp"] or 0) >= 20
                ):
                    record["stratum"] = "SNV:RefCall:2"
            for role, bam in bams.items():
                reads = list(bam.fetch(chrom, pos - 1, pos))
                digests[role].update(f"{site}\n".encode())
                for read in reads:
                    digests[role].update((read.to_string() + "\n").encode())
                record[role] = templates(reads, site)
            record["reason"] = decision(site, record["dn"], record["dt"], independent.get(site))
            if record["stratum"] == "SNV:unresolved" and record["reason"] == "supported":
                record["reason"] = "ambiguous_caller_stratum"
        for role, digest in digests.items():
            alignments[role]["fetched_records_sha256"] = digest.hexdigest()
    summary = {
        "schema": "v4-hard-negatives-v2",
        "sample_id": sample,
        "patient_id": row["patient_id"],
        "source_group": group,
        "split": "train",
        "region": args.region,
        "build": "GRCh38",
        "reference": str(args.fasta),
        "reference_slice_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        "rule": RULE,
        "pre_f2": Counter(before.values()),
        "post_f2": Counter(after.values()),
        "primary": Counter(main.values()),
        "unified": Counter(unified.values()),
        "f2_removed": len(removed),
        "reasons": Counter(r["reason"] for r in rows),
        "strata": Counter(r["stratum"] for r in rows),
        "reviewed": len(independent),
        "tumor_multi_template_sites": {
            stage: sum(r["dt"][stage] >= 2 for r in rows if "dt" in r)
            for stage in ("alt_before_quality", "alt_after_mq", "alt")
        },
        "alignments": alignments,
        "settings": {
            "min_bq": evidence.SETTINGS["min_bq"],
            "min_mq": evidence.SETTINGS["min_mq"],
            "proper_pair": True,
            "baq": False,
            "exclude_flags": evidence.SETTINGS["exclude_flags"],
            "min_depth": MIN_DEPTH,
            "min_tumor_alt_templates": 2,
        },
        "pysam": pysam.__version__,
        "input_sha256": hashes,
        "assay_sha256": report["assay_sha256"] if args.reviews else None,
    }
    return summary, rows


def write_verified(path, payload):
    # Compare against the intended bytes, never a digest computed from a damaged file.
    with path.open("xb") as handle:
        handle.write(payload)
        handle.flush()
        os.fsync(handle.fileno())
    if path.read_bytes() != payload:
        raise OSError(f"Failed readback: {path}")
    return hashlib.sha256(payload).hexdigest()


def publish(out, summary, rows):
    out.mkdir(parents=True, exist_ok=False)
    selected = [record | {"binary_somatic_target": 0} for record in rows if record["reason"] == "supported"]
    files = {"audit.jsonl": rows}
    if selected:
        files["hard_negatives.jsonl"] = selected
    outputs, digests = {}, {}
    for name, records in files.items():
        payload = "".join(json.dumps(record, sort_keys=True) + "\n" for record in records)
        digests[name] = write_verified(out / name, payload.encode())
        outputs[name] = {"rows": len(records), "sha256": digests[name]}
    manifest = dict(summary, outputs=outputs, training_input="hard_negatives.jsonl" if selected else None)
    data = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    digests["manifest.json"] = write_verified(out / "manifest.json", data.encode())
    sums = "".join(f"{digest}  {name}\n" for name, digest in digests.items())
    write_verified(out / "SHA256SUMS", sums.encode())
    for name, digest in digests.items():
        if evidence.sha256(out / name) != digest:
            raise OSError(f"Checksum mismatch: {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--records", type=Path, required=True)
    parser.add_argument("--handoff", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--region", required=True, help="1-based closed interval, e.g. chr19:1-5000000")
    parser.add_argument("--reviews", type=Path)
    parser.add_argument("--assay", type=Path)
    args = parser.parse_args()
    publish(args.output, *audit(args))


if __name__ == "__main__":
    main()
