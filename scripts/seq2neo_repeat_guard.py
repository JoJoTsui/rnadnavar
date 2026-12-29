"""Protect every equivalent indel placement in the final Seq2Neo training masks."""

import csv
import gzip
import zlib
from bisect import bisect_right
from collections.abc import Iterable
from pathlib import Path

import pysam

from scripts.seq2neo_refine_readback import CHROMOSOMES, LEDGER_COLUMNS

Span = tuple[str, int, int]
VERSION = "seq2neo-mixed-hq-v2"
DATA = f"training/{VERSION}"
CHECKS = f"operations/{VERSION}_checks"


def repeat_end(fasta, chrom: str, start: int, ref: str, alt: str) -> int:
    """Return the exclusive end of all right shifts from a left-normalized anchor."""
    end = start + len(ref)
    if len(ref) == len(alt) == 1:
        return end
    if (
        min(len(ref), len(alt)) != 1
        or ref[0] != alt[0]
        or (start > 0 and ref[-1] == alt[-1])
        or fasta.fetch(chrom, start, end).upper() != ref
    ):
        raise ValueError("Expected a left-normalized GRCh38 indel")
    motif = (ref if len(ref) > 1 else alt)[1:]
    offset = 0
    while True:
        # A repeat can continue through more than one reference fetch.
        bases = fasta.fetch(chrom, end, end + 256).upper()
        for base in bases:
            if base != motif[offset % len(motif)]:
                return end
            end += 1
            offset += 1
        if len(bases) < 256:
            return end


def disposition(
    spans: list[Span], capture: dict[str, list[tuple[int, int]]]
) -> list[str]:
    """Check every original observation before dropping any neighboring records."""
    previous = {}
    results = []
    for i, (chrom, start, end) in enumerate(spans):
        chrom_bed = capture.get(chrom, [])
        slot = bisect_right(chrom_bed, (start, float("inf"))) - 1
        reasons = []
        if slot < 0 or chrom_bed[slot][1] < end:
            reasons.append("REPEAT_CAPTURE")
        next_overlaps = (
            i + 1 < len(spans) and spans[i + 1][0] == chrom and spans[i + 1][1] < end
        )
        if previous.get(chrom, 0) > start or next_overlaps:
            reasons.append("REPEAT_OVERLAP")
        previous[chrom] = max(previous.get(chrom, 0), end)
        results.append("|".join(reasons) or ".")
    return results


def write_mask(path: Path, spans: Iterable[Span]) -> None:
    """Write the merged union of already sorted, zero-based, half-open spans."""
    if path.exists() or Path(f"{path}.tbi").exists():
        raise FileExistsError(path)
    merged: list[Span] = []
    for c, p, q in spans:
        if merged and merged[-1][0] == c and p <= merged[-1][2]:
            _, start, end = merged[-1]
            merged[-1] = (c, start, max(q, end))
        else:
            merged.append((c, p, q))
    with pysam.BGZFile(str(path), "w", index=None) as dst:
        for c, p, q in merged:
            dst.write(f"{c}\t{p}\t{q}\n".encode())
    pysam.tabix_index(str(path), preset="bed")


def _verify_bases(path: Path, expected: set[tuple[str, int]]) -> None:
    try:
        with (
            pysam.TabixFile(str(path), index=f"{path}.tbi") as tabix,
            gzip.open(path, "rt") as stream,
        ):
            tabix.check_truncation()
            if tabix.compression != "BGZF" or tabix.contigs != sorted(
                tabix.contigs, key=CHROMOSOMES.__getitem__
            ):
                raise ValueError
            for c in tabix.contigs:
                last = -1
                for raw in tabix.fetch(c):
                    chrom, left, right = raw.split("\t")
                    start, end = int(left), int(right)
                    if (
                        chrom != c
                        or not last < start < end
                        or stream.readline() != raw + "\n"
                    ):
                        raise ValueError
                    for j in range(start, end):
                        expected.remove((c, j))
                    last = end
            if expected or stream.readline():
                raise ValueError
    except (ValueError, KeyError, OSError, EOFError, zlib.error) as exc:
        raise ValueError("Repeat exclusion BED differs from the ledger") from exc


def verify_masks(
    ledger: Path, withheld: Path, reference_exclusion: Path
) -> tuple[int, int]:
    """Independently check coverage and separation after the VCF reconciliation."""
    kept: set[tuple[str, int]] = set()
    held: set[tuple[str, int]] = set()
    with gzip.open(ledger, "rt") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != [*LEDGER_COLUMNS, "end0"]:
            raise ValueError("Missing repeat endpoints")
        for row in reader:
            p, q = int(row["pos0"]), int(row["end0"])
            if q < p + len(row["ref"]) or row["decision"] not in ("KEEP", "HOLD"):
                raise ValueError("Invalid repeat span or decision")
            retain = row["decision"] == "KEEP"
            for j in range(p, q):
                base = row["chrom"], j
                if base in kept or (retain and base in held):
                    raise ValueError("Retained allele overlaps another equivalent span")
                (kept if retain else held).add(base)
    union = held | kept
    counts = len(held), len(union)
    _verify_bases(withheld, held)
    _verify_bases(reference_exclusion, union)
    return counts
