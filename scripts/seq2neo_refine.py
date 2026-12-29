"""Build a versioned, DNA-supported subset of the Seq2Neo v5 training positives."""

import gzip
from pathlib import Path

import polars as pl
import pysam
from polars import col as c

from scripts.seq2neo_refine_inputs import labeled_rows

VERSION = "seq2neo-mixed-hq-v1"


def classify(donor: pl.DataFrame) -> pl.DataFrame:
    """One donor, one row per ordered v5 positive. A dot means retain the original label."""
    somatic = c("label") == "S"
    high_t = c("t_hq_alt")
    # Cover the full REF, including nested deletions. The ordered input comes
    # from a single source VCF. Abutting half-open intervals are disjoint.
    end = c("pos0") + c("ref").str.len_bytes()
    overlap = (c("pos0") < end.cum_max().shift().over("chrom")).fill_null(False) | (
        end > c("pos0").shift(-1).over("chrom")
    ).fill_null(False)
    # The caller counts read ends. The alignment audit collapses mates from the same
    # template. Requiring both closes the historical admission gap at shallow depth.
    normal_trace = (
        (c("n_focal") == 1)
        & (c("n_templates") >= 50)
        & (high_t * c("n_templates") >= 4 * c("t_hq"))
    )
    low_normal = (
        (c("n_hq_alt") == 0)
        & (c("n_mixed_alt") == 0)
        & ((c("n_focal") == 0) | normal_trace)
    )
    inherited = (
        (c("n_hq_alt") >= 5)
        & (c("n_clean_alt_templates") >= 2)
        & (5 * c("n_focal") >= c("n_templates"))
    )
    t_ambiguous = c("t_competing") + c("t_mixed_alt")
    n_ambiguous = c("n_competing") + c("n_mixed_alt")
    # Use a fraction so that an isolated disagreeing read at high depth does not
    # discard an otherwise concordant call. At low ALT count also compare to ALT.
    conditions = {
        "SPAN_OVERLAP": ~overlap,
        "RNA_RESCUE": c("dna_primary"),
        "NATIVE_DEPTH": (c("dp") >= 20) & (c("ad_sum") >= 20) & (c("ad_alt") >= 3),
        "MULTIALLELIC": ~c("old_multi"),
        "TUMOR_DEPTH": c("t_hq") >= 20,
        "NORMAL_DEPTH": c("n_hq") >= 20,
        "TUMOR_ALT": high_t >= 3,
        "TUMOR_CLEAN": c("t_clean_alt_templates") >= 2,
        "FRAGMENT_SPAN": c("t_unique_fragments") >= 2,
        "ORIENTATION": c("t_paired_orientation_min") >= 1,
        "TUMOR_CONFLICT": (10 * t_ambiguous <= c("t_templates"))
        & (2 * t_ambiguous <= c("t_focal")),
        "NORMAL_CONFLICT": (10 * n_ambiguous <= c("n_templates"))
        & (somatic | (2 * n_ambiguous <= c("n_focal"))),
        "SOMATIC_CALLERS": ~somatic
        | ((c("pass_count") >= 2) & c("caller").is_in(["PASS", "RefCall"])),
        "SOMATIC_NORMAL": ~somatic | low_normal,
        "GERMLINE_NORMAL": somatic | (inherited & (c("caller") == "GERMLINE")),
    }
    reasons = pl.concat_str(
        [
            pl.when(~test.fill_null(False)).then(pl.lit(code))
            for code, test in conditions.items()
        ],
        separator="|",
        ignore_nulls=True,
    )
    return donor.with_columns(reasons.replace("", ".").alias("reasons"))


def write_partition(
    source: Path, frame: pl.DataFrame, target: Path, holds: Path, ledger: Path
):
    """Write one donor into fresh staging paths. Hold spans are exclusions only."""
    for p in (
        target,
        holds,
        ledger,
        Path(str(target) + ".tbi"),
        Path(str(holds) + ".tbi"),
    ):
        if p.exists():
            raise FileExistsError(p)
    # Check order and class before writing any labels. One donor fits in memory.
    records = list(labeled_rows(source))
    keys = frame.select("chrom", "pos0", "ref", "alt", "label").rows()
    if keys != [(*k, label) for k, label, line in records]:
        raise ValueError("Evidence must match the ordered source VCF")
    reasons = classify(frame)["reasons"]
    spans = []
    with (
        pysam.BGZFile(str(target), "w", index=None) as out,
        pysam.BGZFile(str(ledger), "w", index=None) as log,
        gzip.open(source, "rb") as header,
    ):
        for line in header:
            if line.startswith(b"#CHROM"):
                out.write(f"##seq2neo_subset={VERSION}\n".encode())
                out.write(line)
                break
            out.write(line)
        log.write(b"chrom\tpos0\tref\talt\tlabel\tdecision\treasons\n")
        for ((chrom, pos, ref, alt), label, raw), reason in zip(
            records, reasons, strict=True
        ):
            if reason == ".":
                out.write(raw.encode())
                decision = "KEEP"
            else:
                decision = "HOLD"
                stop = pos + len(ref)
                if spans and spans[-1][0] == chrom and pos <= spans[-1][2]:
                    spans[-1] = chrom, spans[-1][1], max(stop, spans[-1][2])
                else:
                    spans.append((chrom, pos, stop))
            log.write(
                f"{chrom}\t{pos}\t{ref}\t{alt}\t{label}\t{decision}\t{reason}\n".encode()
            )
    with pysam.BGZFile(str(holds), "w", index=None) as bed:
        for chrom, start, stop in spans:
            bed.write(f"{chrom}\t{start}\t{stop}\n".encode())
    pysam.tabix_index(str(target), preset="vcf")
    pysam.tabix_index(str(holds), preset="bed")
