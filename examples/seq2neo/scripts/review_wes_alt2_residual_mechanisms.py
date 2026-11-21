#!/usr/bin/env python3
"""Measure native IL residual and matched-truth template evidence in three WES libraries."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import tempfile
from collections import Counter
from pathlib import Path

import pysam
from prepare_wes_alt2_review_packet import file_stat
from replay_wes_alt2_inventory import sha256
from replay_wes_alt2_native_il import observation
from replay_wes_alt2_normal_coverage import canonical_key
from review_wes_alt2_templates import (
    END_BASES,
    EXCLUDED_FLAGS,
    METRICS,
    MIN_BASEQ,
    MIN_MAPQ,
    collect,
)

LIBRARIES = ("IL", "FD", "LL")
ROLES = ("tumor", "normal")
ALIGNMENTS = tuple((library, role) for library in LIBRARIES for role in ROLES)
POLICY = {"alternate_libraries": ["FD", "LL"], "minimum_templates": 20, "minimum_concordant_alt_templates": 2}
REPLICATION = ("replicated", "assessed_without_dual_support", "unassessed")
TABLE = "geometry.tsv"
KEY_COLUMNS = ("CHROM", "POS", "REF", "ALT")
ROW_FIELDS = ("group", "pair", "stratum", "il_baq_alt", "il_baq_depth")
SEAL_FILES = ("frozen-plan.json", "calls/somatic.vcf.gz", "calls/manifest.json",
              "recount/counts.tsv", "recount/receipt.json", "evaluation.json")


def document(path):
    return json.loads(path.read_bytes())


def read_plan(path, expected):
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected:
        raise ValueError("frozen residual plan checksum mismatch")
    plan = json.loads(raw)
    if (plan["schema"] != "wes_alt2_residual_replication_plan.v1" or plan["reference"] != "GRCh38"
            or plan["policy"] != POLICY):
        raise ValueError("expected the frozen GRCh38 residual replication protocol")
    inputs = {Path(name): expected_sha for name, expected_sha in plan["inputs"].items()}
    if any(not source.is_absolute() or sha256(source) != digest for source, digest in inputs.items()):
        raise ValueError("frozen residual input checksum mismatch")
    return plan, inputs


def native_seal(inputs):
    (receipt,) = (path for path in inputs if path.name == "SHA256SUMS")
    root = receipt.parent.resolve()
    sealed = {}
    for line in receipt.read_text().splitlines():
        digest, filename = line.split(maxsplit=1)
        path = Path(filename)
        if not path.is_absolute() or not path.resolve().is_relative_to(root) or path in sealed:
            raise ValueError("invalid or duplicate native artifact seal path")
        actual = inputs[path] if path in inputs else sha256(path)
        if actual != digest:
            raise ValueError(f"native artifact seal mismatch: {path}")
        sealed[path] = digest
    for name in SEAL_FILES:
        if receipt.parent / name not in sealed:
            raise ValueError(f"native artifact seal lacks {name}")
    return receipt.parent, sealed, receipt


def stage_receipts(root, sealed, fai_sha):
    plan_path = root / "frozen-plan.json"
    counts, report = root / "recount/counts.tsv", root / "recount/receipt.json"
    calls = root / "calls/manifest.json"
    plan, replay, recount, manifest = (document(path) for path in (plan_path, root / "evaluation.json", report, calls))
    if (plan["schema"] != "wes_alt2_native_il_panel.v1" or replay["schema"] != "wes_alt2_native_il_replay.v1"
            or recount["schema"] != "wes_alt2_native_il_recount.v1"
            or any(source["reference"] != "GRCh38" for source in (plan, replay, recount))
            or recount["plan_sha256"] != sealed[plan_path] or recount["counts_sha256"] != sealed[counts]
            or recount["reference_fai_sha256"] != fai_sha
            or manifest["schema"] != "evosomatic.calls.v1" or manifest["status"] != "COMPLETE"
            or manifest["files"]["somatic.vcf.gz"] != sealed[root / "calls/somatic.vcf.gz"]):
        raise ValueError("native IL stage lineage differs from the sealed GRCh38 panel")
    evidence = replay["inputs"]
    for path, entry in ((plan_path, evidence["plan"]), (calls, evidence["calls"]),
                        (counts, evidence["recount"]["table"]), (report, evidence["recount"]["receipt"])):
        if entry["sha256"] != sealed[path] or Path(entry["path"]).resolve() != path.resolve():
            raise ValueError(f"native evaluator input differs from the sealed artifact: {path}")
    return plan, replay, recount


def read_native_alleles(path):
    calls = set()
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, state, *_ = line.split("\t")
            if state != "PASS" or len(ref) != 1 or len(alt) != 1:
                continue
            key = canonical_key(chrom, pos, ref, alt)
            if key in calls:
                raise ValueError("duplicate SNV in the sealed native callset")
            calls.add(key)
    return calls


def native_support(path, relevant):
    result = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t", strict=True):
            key = canonical_key(*(row[col] for col in KEY_COLUMNS))
            if key not in relevant:
                continue
            if key in result:
                raise ValueError("duplicate relevant SNV in the sealed native recount")
            result[key] = observation(row["tumor_depth"], row["tumor_alt"]) or (0, 0)
    if set(result) != relevant:
        raise ValueError("missing native recount at a retained call")
    return result


def stratum(depth, alt):
    if not depth:
        return "unassessed"
    if alt > 2:
        return "ALT>2"
    return "ALT=2" if alt == 2 else "ALT<2"


def frozen_matching(root, plan, replay, declarations):
    truth = {tuple(key) for key in plan["truth"]}
    other = {tuple(key) for key in plan["other_truth"]}
    removed = {tuple(key) for key in replay["removed_calls"]}
    calls = read_native_alleles(root / "calls/somatic.vcf.gz")
    if truth & other or removed - calls:
        raise ValueError("sealed native truth tiers or removed calls conflict")
    retained = calls - removed
    residual = sorted(retained - truth - other)
    intervention = replay["all_scoped_calls"]["intervention"]
    if (len(residual) != intervention["fp"] or len(retained & truth) != intervention["tp"]
            or len(retained & other) != intervention["indeterminate"] or len(truth - retained) != intervention["fn"]):
        raise ValueError("native retained calls and truth disagree with the sealed metrics")
    support = native_support(root / "recount/counts.tsv", retained)
    controls = {key for key in retained & truth if stratum(*support[key]) == "ALT>2"}
    expected, pairing = {}, {}

    def role_row(key, group, pair):
        depth, alt = support[key]
        expected[key] = {"allele": list(key), "group": group, "pair": pair,
                         "stratum": stratum(depth, alt), "il_baq_depth": depth, "il_baq_alt": alt}

    for key in residual:
        depth, alt = support[key]
        pair = ":".join(map(str, key)) if stratum(depth, alt) == "ALT>2" else None
        role_row(key, "residual", pair)
        if pair is not None:
            def distance(control, *, alt=alt, depth=depth):
                control_depth, control_alt = support[control]
                return abs(control_alt - alt), abs(math.log(control_depth / depth)), control

            matches = sorted(controls, key=distance)[:2]
            if len(matches) != 2:
                raise ValueError("frozen ALT>2 residual lacks two unique truth controls")
            pairing[pair] = (key, matches)
            for control in matches:
                controls.remove(control)
                role_row(control, "truth_control", pair)

    by_key = {tuple(row["allele"]): row for row in declarations}
    if len(by_key) != len(declarations) or by_key != expected:
        raise ValueError("frozen residual rows disagree with sealed calls, truth, strata or matching")
    return expected, pairing


def bind_alignments(path, recount):
    names = {(f"WES_{library}_1", role, kind)
             for library, role in ALIGNMENTS for kind in ("bam", "bai")}
    entries = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t", strict=True):
            key = tuple(row[name] for name in ("pair_id", "role", "data_type"))
            if key in names:
                if key in entries or row["verification"] != "md5":
                    raise ValueError("duplicate or unverified native library role in the GIAB manifest")
                entries[key] = row
    if set(entries) != names:
        raise ValueError("GIAB manifest lacks the exact six indexed native WES alignments")

    bindings = {}
    for library, role in ALIGNMENTS:
        bam, bai = (entries[f"WES_{library}_1", role, kind] for kind in ("bam", "bai"))
        alignment, index = Path(bam["path"]), Path(bai["path"])
        stats, index_stats = file_stat(alignment), file_stat(index)
        if (not alignment.is_absolute() or not index.is_absolute()
                or stats["size"] != int(bam["bytes"]) or index_stats["size"] != int(bai["bytes"])):
            raise ValueError(f"published native {library}/{role} file size or path mismatch")
        index_bytes = index.read_bytes()
        if hashlib.md5(index_bytes, usedforsecurity=False).hexdigest() != bai["md5"]:
            raise ValueError(f"published native {library}/{role} index MD5 mismatch")
        index_sha = hashlib.sha256(index_bytes).hexdigest()
        if library == "IL":
            prior = recount["bindings"][f"{role}_dna"]
            if (not alignment.samefile(prior["alignment"]["path"]) or not index.samefile(prior["index"]["path"])
                    or index_sha != prior["index"]["sha256"]
                    or any(value != prior["alignment"][key] for key, value in stats.items()
                           if key in prior["alignment"] and key != "device")):
                raise ValueError(f"native IL {role} differs from its sealed recount alignment")
        bindings[library, role] = {
            "library": library, "role": role,
            "alignment": {"path": str(alignment), "published_md5": bam["md5"], **stats},
            "index": {"path": str(index), "md5": bai["md5"], "sha256": index_sha, **index_stats},
        }
    if len({(row["alignment"]["device"], row["alignment"]["inode"]) for row in bindings.values()}) != len(ALIGNMENTS):
        raise ValueError("expected six distinct indexed native WES alignment files")
    return bindings


class SampledAlignment:
    """Record the ordered reference intervals and input records sent to the existing collector."""

    def __init__(self, bam):
        self.bam = bam
        self.digest = hashlib.sha256()
        self.records = 0

    def fetch(self, chrom, start, stop):
        self.digest.update(f"{chrom}\t{start}\t{stop}\n".encode())
        for read in self.bam.fetch(chrom, start, stop):
            self.digest.update(read.to_string().encode("utf-8") + b"\n")
            self.records += 1
            yield read


def measures(table, rows, bindings, reference_path, fai):
    evidence = {key: {} for key in rows}
    with (table.open("w", newline="") as stream,
          pysam.FastaFile(str(reference_path), filepath_index=str(fai)) as reference):
        writer = csv.DictWriter(
            stream, (*KEY_COLUMNS, *ROW_FIELDS, "library", "role", "status", *METRICS,
                     "concordant_alt_templates", "threshold_status"), delimiter="\t",
        )
        writer.writeheader()
        for chrom, pos, ref, _ in rows:
            if reference.fetch(chrom, pos - 1, pos).upper() != ref:
                raise ValueError(f"frozen allele REF differs from bound FASTA at {chrom}:{pos}")
        for (library, role), bound in bindings.items():
            bam, bai = (Path(bound[kind]["path"]) for kind in ("alignment", "index"))
            with pysam.AlignmentFile(str(bam), "rb", index_filename=str(bai), require_index=True) as alignment:
                sampled = SampledAlignment(alignment)
                for key, row in sorted(rows.items()):
                    chrom, pos, _, alt = key
                    if alignment.get_reference_length(chrom) != reference.get_reference_length(chrom):
                        raise ValueError(f"{bam}: contig length differs from bound FASTA at {chrom}")
                    values = collect(sampled, chrom, pos - 1, alt)
                    depth = values["usable_templates"]
                    concordant = values["alt_templates"] - values["conflicting_templates"] if depth != "" else ""
                    status = ("unassessed" if depth == "" or depth < POLICY["minimum_templates"]
                              else "has_support" if concordant >= POLICY["minimum_concordant_alt_templates"]
                              else "assessed_without_support")
                    evidence[key][library, role] = status
                    writer.writerow({**dict(zip(KEY_COLUMNS, key, strict=True)), **{field: row[field] for field in ROW_FIELDS},
                                     "library": library, "role": role, **values,
                                     "concordant_alt_templates": concordant, "threshold_status": status})
                bound["sampled_alignments_sha256"] = sampled.digest.hexdigest()
                bound["sampled_alignment_fetch_records"] = sampled.records
            for kind, path in (("alignment", bam), ("index", bai)):
                if any(bound[kind][field] != now for field, now in file_stat(path).items()):
                    raise ValueError(f"native {library}/{role} {kind} changed during template collection")
            if sha256(bai) != bound["index"]["sha256"]:
                raise ValueError(f"native {library}/{role} index content changed during template collection")
    if any(set(site) != set(ALIGNMENTS) for site in evidence.values()):
        raise ValueError("geometry output is missing a site/library/role combination")
    return evidence


def summarize(rows, pairing, evidence):
    grouped, pairs, site_reports = {}, [], {}
    for key, row in rows.items():
        statuses = evidence[key]
        alternate = [statuses[library, "tumor"] for library in POLICY["alternate_libraries"]]
        dual = ("unassessed" if "unassessed" in alternate
                else "replicated" if all(status == "has_support" for status in alternate)
                else "assessed_without_dual_support")
        normals = [statuses[library, "normal"] for library in LIBRARIES]
        normal = ("support_observed" if "has_support" in normals else "unassessed" if "unassessed" in normals
                  else "assessed_without_support")
        site_reports[key] = {
            **row, "dual_replication": dual, "secondary_normal": normal,
            "tumor_by_library": {library: statuses[library, "tumor"] for library in LIBRARIES},
            "normal_by_library": {library: statuses[library, "normal"] for library in LIBRARIES},
        }
        grouped.setdefault((row["group"], row["stratum"]), Counter())[dual] += 1
    for pair, (key, controls) in pairing.items():
        residual = site_reports[key]
        matches = [{**site_reports[other],
                    "abs_il_baq_alt_difference": abs(rows[other]["il_baq_alt"] - residual["il_baq_alt"]),
                    "abs_il_baq_log_depth_ratio": abs(math.log(rows[other]["il_baq_depth"] / residual["il_baq_depth"]))}
                   for other in controls]
        pairs.append({**residual, "pair": pair, "residual": residual, "controls": matches})

    def totals(counter):
        return {"denominator": sum(counter.values()), **{name: counter[name] for name in REPLICATION}}

    return {"primary": {group: totals(grouped.get((group, "ALT>2"), Counter()))
                        for group in ("residual", "truth_control")},
            "by_stratum": [{"group": group, "stratum": sub, **totals(counts)} for (group, sub), counts in sorted(grouped.items())],
            "matched_pairs": pairs, "sites": [site_reports[key] for key in sorted(site_reports)]}


def run(plan_path, expected, outdir):
    if os.path.lexists(outdir):
        raise ValueError("output directory must be fresh")
    plan, inputs = read_plan(plan_path, expected)
    root, sealed, seal = native_seal(inputs)
    fai, giab = Path(plan["reference_fai"]), Path(plan["giab_manifest"])
    (index_metadata,) = (path for path in inputs if path.name == "reference-index.json")
    index = document(index_metadata)
    if index["sha256"] != inputs[fai] or fai.suffix != ".fai":
        raise ValueError("frozen analysis FAI differs from the native reference index")
    reference = fai.with_suffix("")
    reference_stat = file_stat(reference)
    native, replay, recount = stage_receipts(root, sealed, inputs[fai])
    rows, pairs = frozen_matching(root, native, replay, plan["rows"])
    bindings = bind_alignments(giab, recount)

    with tempfile.TemporaryDirectory(prefix=".il-residual-geometry-", dir=outdir.parent) as temp:
        stage = Path(temp) / "packet"
        stage.mkdir(mode=0o700)
        table = stage / TABLE
        evidence = measures(table, rows, bindings, reference, fai)
        if (file_stat(reference) != reference_stat or sha256(fai) != inputs[fai]
                or sha256(giab) != inputs[giab] or sha256(plan_path) != expected):
            raise ValueError("reference or frozen plan input changed during template review")
        report = {
            "schema": "wes_alt2_residual_replication_report.v1", "state": "exploratory", "reference": "GRCh38",
            "scope": "Technical replication within the same SEQC2 donor, conditional on the native IL residual challenge panel.",
            "independent_validation_needed": True, "training_approved": False, "policy": POLICY,
            "template_collection": {"mapq": MIN_MAPQ, "baseq": MIN_BASEQ, "excluded_flags": EXCLUDED_FLAGS,
                                    "terminal_bases": END_BASES, "baq": False,
                                    "identity": "read group and query name; discordant templates excluded from concordant ALT"},
            "inputs": {
                "plan": {"path": str(plan_path), "sha256": expected},
                "native_seal": {"path": str(seal), "sha256": inputs[seal]},
                "giab_manifest": {"path": str(giab), "sha256": inputs[giab]},
                "reference": {"path": str(reference), "published_sha256": index["reference_sha256"], **reference_stat},
                "reference_fai": {"path": str(fai), "sha256": inputs[fai]},
                "alignments": list(bindings.values()),
            },
            "environment": {"python": platform.python_version(), "pysam": pysam.__version__},
            "implementation_sha256": sha256(Path(__file__)),
            "outputs": {TABLE: {"rows": len(rows) * len(ALIGNMENTS), "sha256": sha256(table)}},
            **summarize(rows, pairs, evidence),
        }
        (stage / "summary.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
        if os.path.lexists(outdir):
            raise ValueError("output directory must be fresh")
        os.rename(stage, outdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--plan-sha256", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    try:
        run(args.plan.resolve(), args.plan_sha256, args.outdir.absolute())
    except (OSError, EOFError, ValueError, KeyError, IndexError, TypeError, csv.Error) as error:
        parser.exit(2, f"native IL residual review failed: {error}\n")


if __name__ == "__main__":
    main()
