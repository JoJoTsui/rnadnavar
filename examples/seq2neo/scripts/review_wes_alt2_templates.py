#!/usr/bin/env python3
"""Report exploratory read geometry for exact leads from a paired WES review."""

import argparse
import csv
import json
import os
import platform
import tempfile
from collections import defaultdict
from pathlib import Path

import pysam
from audit_wes_alt2_evidence import read_json, write_json
from prepare_wes_alt2_review_packet import ROLES as PILEUP_ROLES
from prepare_wes_alt2_review_packet import file_stat, released_pools
from replay_wes_alt2_inventory import KEY, TRAIN, allele_key, bind, sha256, tsv_reader

ROLE_INPUTS = {
    "source_tumor": ("sample_id", "tumor_dna"),
    "source_normal": ("sample_id", "normal_dna"),
    "alternate_tumor": ("alternate_sample_id", "tumor_dna"),
    "alternate_normal": ("alternate_sample_id", "normal_dna"),
}
METRICS = (
    "usable_depth",
    "usable_templates",
    "alt_records",
    "alt_templates",
    "both_alt_mates_templates",
    "conflicting_templates",
    "alt_terminal_records",
    "alt_forward_records",
    "alt_reverse_records",
    "alt_soft_clipped_records",
)
PRIOR_FIELDS = (
    *KEY,
    "alternate_sample_id",
    "required_zero_alt_depth_95",
    "review_state",
    *(
        f"{role}_{field}"
        for role in PILEUP_ROLES
        for field in ("depth", "alt", "status")
    ),
)
OUTPUT = "templates.tsv"
OUTPUT_FIELDS = (
    *KEY,
    "alternate_sample_id",
    "lead",
    "role",
    "status",
    *METRICS,
    "prior_baq_depth",
    "prior_baq_alt",
    "prior_baq_status",
    "review_state",
)
# Opt-in mate opportunity measurements; the legacy recount contract above
# is unchanged for existing callers.
MATE_OPPORTUNITY_METRICS = (
    "dual_mate_alt_templates",
    "discordant_alt_mate_templates",
)
MIN_MAPQ = 20
MIN_BASEQ = 20
END_BASES = 5
# Unmapped, secondary, QC-failed, duplicate, and supplementary.
EXCLUDED_FLAGS = 0xF04
BASES = frozenset("ACGT")


def review_lead(row):
    alt = row["alternate_tumor_alt"]
    normal_depth = row["alternate_normal_depth"]
    if (
        alt
        and int(alt) >= 2
        and row["alternate_normal_alt"] == "0"
        and int(normal_depth) >= 20
    ):
        return "positive_corroboration_lead"
    if (
        row["alternate_tumor_status"] == "zero_alt_at_or_above_depth"
        and alt == "0"
        and int(row["alternate_tumor_depth"]) >= int(row["required_zero_alt_depth_95"])
    ):
        return "adequately_covered_zero_lead"
    return None


def read_rows(path, required):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = tsv_reader(stream, required, path)
        columns = reader.fieldnames
        rows = {}
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}: incorrect TSV row width")
            key = allele_key(row, KEY, row["sample_id"], path)
            if key[1] not in TRAIN or key in rows:
                raise ValueError(f"{path}: out-of-split or duplicate exact allele key")
            rows[key] = row
    return rows, columns


def selected_leads(queue, observations, declaration):
    prior_binding = bind(observations, declaration["sha256"])
    prior, columns = read_rows(observations, PRIOR_FIELDS)
    if len(prior) != declaration["rows"]:
        raise ValueError("prior observation count differs from the receipt")
    queued, _ = read_rows(queue, (*columns, "lead"))
    if not queued:
        raise ValueError("expected at least one queued lead")
    by_sample = defaultdict(dict)
    for key, row in queued.items():
        if key not in prior or any(row[name] != prior[key][name] for name in columns):
            raise ValueError(
                f"{queue}: exact row differs from the prior observation: {key}"
            )
        if (
            row["lead"] != review_lead(prior[key])
            or row["review_state"] != "specimen_linkage_and_independent_review_required"
        ):
            raise ValueError(f"{queue}: expected a bounded unadjudicated lead: {key}")
        by_sample[key[0]][key] = row
    return by_sample, prior_binding


def bind_index(alignment, prior):
    current = file_stat(alignment)
    if prior:
        old = prior["alignment"]
        if not alignment.samefile(old["path"]) or any(
            current[field] != old[field] for field in ("inode", "mtime_ns", "size")
        ):
            raise ValueError(
                f"{alignment}: BAM differs from the prior observation input"
            )
        index = Path(prior["index"]["path"])
        index_binding = bind(index, prior["index"]["sha256"])
    else:
        candidates = [
            alignment.with_suffix(suffix)
            for suffix in (".bam.bai", ".bai", ".bam.csi", ".csi")
        ]
        index = next(
            (candidate for candidate in candidates if candidate.is_file()), None
        )
        if index is None:
            raise ValueError(f"{alignment}: no BAI or CSI index")
        index_binding = {"path": str(index), "sha256": sha256(index)}
    return {
        "alignment": {"path": str(alignment), **current},
        "index": {**index_binding, **file_stat(index)},
    }


def resolve_roles(sample, rows, receipt, pools, pool_bindings):
    prior = receipt["inputs"]["pairs"][sample]
    first = next(iter(rows.values()))
    alternate = prior["alternate_sample_id"]
    if (
        not alternate
        or alternate == sample
        or any(row["alternate_sample_id"] != alternate for row in rows.values())
    ):
        raise ValueError(f"{sample}: alternate identity differs from the prior receipt")
    roles = {}
    for role, (sample_field, bam_field) in ROLE_INPUTS.items():
        identity = first[sample_field]
        if identity in pools["reserved"] or identity not in pools["train_pool"]:
            raise ValueError(
                f"{identity}: sample must be in the released training pool and outside reserved"
            )
        path = (
            Path(pool_bindings["train_pool"]["path"]).parent
            / pools["train_pool"][identity][bam_field]
        ).resolve()
        if path.suffix != ".bam":
            raise ValueError(f"{path}: expected an indexed BAM")
        roles[role] = bind_index(path, prior[role] if role in PILEUP_ROLES else None)
    return roles


def template_observations(bam, chrom, locus):
    """Group usable observations at a zero-based locus by read group and name."""
    templates = defaultdict(list)
    for read in bam.fetch(chrom, locus, locus + 1):
        if (
            read.flag & EXCLUDED_FLAGS
            or not read.is_paired
            or not read.is_proper_pair
            or read.mate_is_unmapped
            or read.mapping_quality < MIN_MAPQ
        ):
            continue
        sequence, qualities = read.query_sequence, read.query_qualities
        if not sequence or qualities is None:
            continue
        query = next(
            (
                query
                for query, ref in read.get_aligned_pairs(matches_only=True)
                if ref == locus
            ),
            None,
        )
        if (
            query is None
            or qualities[query] < MIN_BASEQ
            or sequence[query] not in BASES
        ):
            continue
        name = read.query_name
        if not name or name == "*":
            raise ValueError(
                f"accepted alignment has a missing query name at {chrom}:{locus + 1}"
            )
        group = read.get_tag("RG") if read.has_tag("RG") else None
        templates[group, name].append(
            (
                sequence[query],
                read.flag & 0xC0,
                read.is_reverse,
                min(query, len(sequence) - 1 - query) < END_BASES,
                any(op == pysam.CSOFT_CLIP for op, _ in read.cigartuples),
            )
        )

    return templates


def collect(bam, chrom, locus, alt, *, include_mate_opportunity=False):
    """Count usable templates at one locus.

    With ``include_mate_opportunity`` the recount also measures templates whose
    ALT-bearing observations have both mate ordinals observed at the site and
    templates whose ALT sits on one mate while the other mate carries a
    different usable base. The legacy output contract is preserved exactly
    when the option is off.
    """
    templates = template_observations(bam, chrom, locus)
    if not templates:
        empty = dict.fromkeys(METRICS, "")
        if include_mate_opportunity:
            empty.update(dict.fromkeys(MATE_OPPORTUNITY_METRICS, ""))
        return {"status": "no_usable_base", **empty}
    alt_templates = both_mates = conflicts = count = terminal = reverse = clipped = 0
    dual_mate = discordant_mate = 0
    for observations in templates.values():
        supporting = [row for row in observations if row[0] == alt]
        if not supporting:
            continue
        alt_templates += 1
        both_mates += {0x40, 0x80} <= {row[1] for row in supporting}
        conflicts += len(supporting) != len(observations)
        count += len(supporting)
        reverse += sum(row[2] for row in supporting)
        terminal += sum(row[3] for row in supporting)
        clipped += sum(row[4] for row in supporting)
        if include_mate_opportunity:
            # A template is ALT-bearing; mate opportunity is measured over the
            # mate ordinals observed at the site, not over ALT support alone.
            ordinals = {row[1] for row in observations} & {0x40, 0x80}
            alt_ordinals = {row[1] for row in supporting} & {0x40, 0x80}
            if len(ordinals) == 2:
                dual_mate += 1
                contrary_ordinals = {row[1] for row in observations if row[0] != alt}
                discordant_mate += (
                    (0x40 in alt_ordinals and 0x80 in contrary_ordinals)
                    or (0x80 in alt_ordinals and 0x40 in contrary_ordinals)
                )
    result = {
        "status": "alt_observed" if count else "zero_alt",
        "usable_depth": sum(map(len, templates.values())),
        "usable_templates": len(templates),
        "alt_records": count,
        "alt_templates": alt_templates,
        "both_alt_mates_templates": both_mates,
        "conflicting_templates": conflicts,
        "alt_terminal_records": terminal,
        "alt_forward_records": count - reverse,
        "alt_reverse_records": reverse,
        "alt_soft_clipped_records": clipped,
    }
    if include_mate_opportunity:
        result["dual_mate_alt_templates"] = dual_mate
        result["discordant_alt_mate_templates"] = discordant_mate
    return result


def write_geometry(writer, sample_rows, roles, reference):
    for role, inputs in roles.items():
        alignment = Path(inputs["alignment"]["path"])
        index = Path(inputs["index"]["path"])
        with pysam.AlignmentFile(
            alignment, "rb", index_filename=str(index), require_index=True
        ) as bam:
            for key, row in sorted(sample_rows.items()):
                _, chrom, pos, ref, alt = key
                if bam.get_reference_length(chrom) != reference.get_reference_length(
                    chrom
                ):
                    raise ValueError(
                        f"{alignment}: BAM contig length differs from analysis reference: {chrom}"
                    )
                if reference.fetch(chrom, pos - 1, pos).upper() != ref:
                    raise ValueError(
                        f"{chrom}:{pos}: queued reference differs from the analysis reference"
                    )
                values = collect(bam, chrom, pos - 1, alt)
                writer.writerow(
                    {
                        **{
                            field: row[field]
                            for field in (
                                *KEY,
                                "alternate_sample_id",
                                "lead",
                                "review_state",
                            )
                        },
                        "role": role,
                        **values,
                        **{
                            f"prior_baq_{field}": row.get(f"{role}_{field}", "")
                            for field in ("depth", "alt", "status")
                        },
                    }
                )
        if any(
            file_stat(path)
            != {key: declared[key] for key in ("size", "mtime_ns", "device", "inode")}
            for path, declared in (
                (alignment, inputs["alignment"]),
                (index, inputs["index"]),
            )
        ):
            raise ValueError(
                f"{alignment}: BAM or index changed during template review"
            )
        bind(index, inputs["index"]["sha256"])


def run(queue, packet, outdir):
    if outdir.exists() or outdir.is_relative_to(packet):
        raise ValueError("provide a fresh output directory outside the prior packet")
    receipt_path = packet / "receipt.json"
    queue_sha, receipt_sha = sha256(queue), sha256(receipt_path)
    receipt = read_json(receipt_path, "wes_alt2_exploratory_review_packet.v1")
    if (
        receipt["adjudication"] != "not_performed"
        or receipt["training_approved"] is not False
    ):
        raise ValueError("prior receipt must be exploratory and unadjudicated")
    observations = packet / "observations.tsv"
    selected, observation_binding = selected_leads(
        queue, observations, receipt["outputs"][observations.name]
    )
    pools, pool_bindings = released_pools(receipt)
    roles = {
        sample: resolve_roles(sample, rows, receipt, pools, pool_bindings)
        for sample, rows in sorted(selected.items())
    }
    details = receipt["reference"]
    if details["build"] != "GRCh38":
        raise ValueError("prior receipt must use GRCh38")
    reference = Path(details["path"])
    fai = reference.with_name(reference.name + ".fai")
    reference_binding = bind(reference, details["fasta_sha256"])
    fai_binding = bind(fai, details["fai_sha256"])
    reference_stat = file_stat(reference)
    with tempfile.TemporaryDirectory(
        dir=outdir.parent, prefix=f".{outdir.name}."
    ) as staging:
        stage = Path(staging) / "packet"
        stage.mkdir()
        table = stage / OUTPUT
        with (
            pysam.FastaFile(str(reference)) as fasta,
            table.open("w", encoding="utf-8", newline="") as stream,
        ):
            writer = csv.DictWriter(stream, fieldnames=OUTPUT_FIELDS, delimiter="\t")
            writer.writeheader()
            for sample, rows in sorted(selected.items()):
                write_geometry(writer, rows, roles[sample], fasta)

        for declaration in (
            {"path": str(queue), "sha256": queue_sha},
            {"path": str(receipt_path), "sha256": receipt_sha},
            observation_binding,
            fai_binding,
            *pool_bindings.values(),
        ):
            bind(Path(declaration["path"]), declaration["sha256"])
        if file_stat(reference) != reference_stat:
            raise ValueError("reference changed during template review")
        sites = sum(map(len, selected.values()))
        rows = sites * len(ROLE_INPUTS)
        write_json(
            stage / "receipt.json",
            {
                "schema": "wes_alt2_exploratory_template_review.v1",
                "adjudication": "not_performed",
                "training_approved": False,
                "inputs": {
                    "queue": {"path": str(queue), "sha256": queue_sha},
                    "prior_receipt": {"path": str(receipt_path), "sha256": receipt_sha},
                    "prior_observations": observation_binding,
                    "sample_pools": pool_bindings,
                    "alignments": roles,
                },
                "reference": {
                    "build": "GRCh38",
                    "fasta": reference_binding,
                    "fai": fai_binding,
                },
                "policy": {
                    "min_mapq": MIN_MAPQ,
                    "min_stored_baseq": MIN_BASEQ,
                    "terminal_bases": END_BASES,
                    "excluded_flags": EXCLUDED_FLAGS,
                    "requires_proper_pair": True,
                    "baq": False,
                    "template_identity": "read-group and query name within an alignment",
                    "mate_overlap_adjusted": False,
                    "pos_basis": "VCF 1-based",
                },
                "environment": {
                    "python": platform.python_version(),
                    "pysam": pysam.__version__,
                    "samtools": pysam.__samtools_version__,
                },
                "implementation_sha256": sha256(Path(__file__)),
                "sites": sites,
                "outputs": {OUTPUT: {"rows": rows, "sha256": sha256(table)}},
            },
        )
        if outdir.exists() or outdir.is_symlink():
            raise ValueError("output directory already exists")
        os.rename(stage, outdir)
    print(
        json.dumps(
            {
                "state": "exploratory",
                "sites": sites,
                "rows": rows,
                "outdir": str(outdir),
            }
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("queue", "packet-dir", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.outdir.is_symlink():
            raise ValueError("output directory must be fresh")
        run(args.queue.resolve(), args.packet_dir.resolve(), args.outdir.resolve())
    except (OSError, ValueError, TypeError, KeyError, AttributeError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
