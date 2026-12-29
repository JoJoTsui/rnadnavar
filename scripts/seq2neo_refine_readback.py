"""Independent readback of a single donor's Seq2Neo positive partition."""

import csv
import gzip
import re
import zlib
from collections.abc import Generator
from contextlib import closing
from pathlib import Path

import pysam

LABELS = {"germline": "Germline", "somatic": "Somatic"}
CHROMOSOMES = {f"chr{i}": i for i in range(2, 21)}
VCF_COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
LEDGER_COLUMNS = ["chrom", "pos0", "ref", "alt", "label", "decision", "reasons"]


def _vcf_lines(path: Path) -> Generator[str, None, None]:
    """Compare unmodified data lines against per-contig tabix queries."""
    try:
        with gzip.open(f"{path}.tbi", "rb") as index:
            if index.read(4) != b"TBI\x01":
                raise ValueError
        with (
            gzip.open(path, "rt", encoding="utf-8", newline="") as stream,
            pysam.TabixFile(str(path), index=f"{path}.tbi", encoding="utf-8") as tabix,
        ):
            if (
                tabix.compression != "BGZF"
                or stream.readline().rstrip("\r\n") != "##fileformat=VCFv4.2"
            ):
                raise ValueError
            tabix.check_truncation()
            reference = []
            for line in stream:
                if not line.startswith("##"):
                    break
                if line.startswith(("##reference=", "##fileformat=")):
                    reference.append(line.rstrip("\r\n"))
            else:
                raise ValueError
            if (
                reference != ["##reference=GRCh38"]
                or line.rstrip("\r\n") != VCF_COLUMNS
            ):
                raise ValueError

            indexed = ((c, row) for c in tabix.contigs for row in tabix.fetch(c))
            for raw in stream:
                if next(indexed, None) != (raw.partition("\t")[0], raw.rstrip("\r\n")):
                    raise ValueError
                yield raw
            if next(indexed, None) is not None:
                raise ValueError
    except (OSError, ValueError, EOFError, NotImplementedError, zlib.error):
        raise ValueError("Invalid VCF header, BGZF stream or tabix readback") from None


def _ledger_rows(path: Path) -> Generator[list[str], None, None]:
    try:
        with gzip.open(path, "rt", encoding="utf-8") as stream:
            if stream.readline().rstrip("\n").split("\t")[:7] != LEDGER_COLUMNS:
                raise ValueError("Invalid ledger header")
            for line in stream:
                row = line.rstrip("\n").split("\t")
                if len(row) < 7:
                    raise ValueError("Incomplete ledger row")
                decision, reasons = row[5:7]
                if decision == "KEEP":
                    if reasons != ".":
                        raise ValueError("Unexpected reason for retained allele")
                elif decision != "HOLD" or any(
                    token.strip() in ("", ".") for token in reasons.split("|")
                ):
                    raise ValueError("Invalid ledger decision or hold reason")
                yield row
    except (OSError, UnicodeError, EOFError, zlib.error):
        raise ValueError("Unreadable ledger") from None


def _allele(line: str) -> tuple[str, int, str, str, str]:
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) != 8 or not all(fields):
        raise ValueError("Expected eight nonempty VCF fields")
    chrom, pos, _, ref, alt, _, status, info = fields
    if (
        chrom not in CHROMOSOMES
        or status != "PASS"
        or not re.fullmatch("[1-9][0-9]{0,8}", pos)
        or not re.fullmatch("[ACGT]+", ref)
        or not re.fullmatch("[ACGT]+", alt)
        or ref == alt
    ):
        raise ValueError("Invalid positive allele or position")
    tags = {}
    for item in info.split(";"):
        key, _, value = item.partition("=")
        if not key or key in tags:
            raise ValueError("Missing or duplicate VCF annotation key")
        tags[key] = value
    if (
        tags.get("DS_LABEL") not in LABELS
        or tags.get("TRAINING_ELIGIBLE") != "NO"
        or tags.get("THREE_CLASS_POLICY") != "separated_three_class_v2"
    ):
        raise ValueError("Invalid source label or policy")
    return chrom, int(pos) - 1, ref, alt, LABELS[tags["DS_LABEL"]]


def verify_partition(
    source_vcf: Path, retained_vcf: Path, ledger_tsv_gz: Path
) -> dict[str, dict[str, int]]:
    """Reconcile every original positive with its ledger decision and retained line."""
    counts = {
        part: dict.fromkeys(LABELS.values(), 0)
        for part in ("source", "retained", "withheld")
    }
    previous = (0, 0)
    seen = set()
    ends = {"retained": (0, 0), "withheld": (0, 0)}
    with (
        closing(_vcf_lines(source_vcf)) as source,
        closing(_vcf_lines(retained_vcf)) as kept,
        closing(_ledger_rows(ledger_tsv_gz)) as ledger,
    ):
        for line in source:
            chrom, pos0, ref, alt, label = _allele(line)
            locus = (CHROMOSOMES[chrom], pos0)
            if locus < previous:
                raise ValueError("Unsorted source VCF")
            if locus != previous:
                seen.clear()
                previous = locus
            if (ref, alt) in seen:
                raise ValueError("Duplicate source allele")
            seen.add((ref, alt))

            row = next(ledger, None)
            if not row or row[:5] != [chrom, str(pos0), ref, alt, label[0]]:
                raise ValueError("Ledger allele or label differs from source")
            if row[5] == "KEEP":
                part, other = "retained", "withheld"
                if next(kept, None) != line:
                    raise ValueError("Retained VCF differs from source")
            else:
                part, other = "withheld", "retained"
            # The furthest exclusive REF end covers nested, shorter alleles too.
            if locus < ends[other]:
                raise ValueError("Retained and withheld REF spans overlap")
            ends[part] = max(ends[part], (locus[0], pos0 + len(ref)))
            counts["source"][label] += 1
            counts[part][label] += 1
        if next(kept, None) is not None or next(ledger, None) is not None:
            raise ValueError("Unexpected retained VCF or ledger records")
    return counts


def verify_exclusions(ledger: Path, bed: Path) -> int:
    """After VCF reconciliation, independently compare the full held bases with both BED reads."""
    expected = set()
    kept = set()
    with gzip.open(ledger, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ref, alt = row["ref"], row["alt"]
            if min(len(ref), len(alt)) != 1 or (
                len(ref) != len(alt) and ref[0] != alt[0]
            ):
                raise ValueError("Expected an SNV or anchored simple indel")
            p = int(row["pos0"])
            for j in range(p, p + len(ref)):
                base = row["chrom"], j
                if row["decision"] == "KEEP":
                    if base in kept or base in expected:
                        raise ValueError("Retained REF overlap")
                    kept.add(base)
                elif row["decision"] == "HOLD":
                    if base in kept:
                        raise ValueError("Retained REF overlap")
                    expected.add(base)
                else:
                    raise ValueError("Unknown decision")
    total = len(expected)
    try:
        with (
            pysam.TabixFile(str(bed), index=f"{bed}.tbi") as index,
            gzip.open(bed, "rt") as stream,
        ):
            index.check_truncation()
            if index.compression != "BGZF" or index.contigs != sorted(
                index.contigs, key=lambda c: int(c[3:])
            ):
                raise ValueError
            for c in index.contigs:
                previous_end = -1
                for line in index.fetch(c):
                    chrom, start, end = line.split("\t")
                    a, b = int(start), int(end)
                    if (
                        chrom != c
                        or not previous_end < a < b
                        or stream.readline() != line + "\n"
                    ):
                        raise ValueError
                    for j in range(a, b):
                        expected.remove((chrom, j))
                    previous_end = b
            if expected or stream.readline():
                raise ValueError
    except (ValueError, KeyError, OSError, EOFError, zlib.error) as error:
        raise ValueError(
            "Withheld BED or its tabix index differs from the HOLD union"
        ) from error
    return total
