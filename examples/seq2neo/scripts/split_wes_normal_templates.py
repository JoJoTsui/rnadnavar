"""Partition a coordinate-sorted BAM into disjoint whole-template halves."""

from contextlib import ExitStack
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam


SEED = "v35-no-change-v1"
HALVES = ("A", "B")


def template_half(library, read_group, query_name):
    """Hash physical identity without using bases, quality, or alignment flags."""
    if not query_name or query_name == "*":
        raise ValueError("template query name is missing")
    payload = json.dumps((SEED, library, read_group, query_name),
                         separators=(",", ":"), ensure_ascii=True).encode()
    return HALVES[sha256(payload).digest()[0] & 1]


def split_templates(library, source, destinations):
    """Write each alignment record unchanged to its template's assigned half."""
    if destinations.keys() != set(HALVES):
        raise ValueError("expected destinations for halves A and B")
    paths = {Path(p).resolve() for p in destinations.values()}
    if len(paths) != len(HALVES) or any(os.path.lexists(p) for p in destinations.values()):
        raise ValueError("half destinations must be distinct and fresh")
    counts = dict.fromkeys(HALVES, 0)
    with ExitStack() as staging:
        staged = {
            half: Path(staging.enter_context(TemporaryDirectory(
                prefix=".template-half-", dir=Path(path).parent))) / "half.bam"
            for half, path in destinations.items()
        }
        with ExitStack() as handles:
            input_bam = handles.enter_context(pysam.AlignmentFile(str(source), "rb"))
            halves = {half: handles.enter_context(pysam.AlignmentFile(
                str(p), "wb", template=input_bam)) for half, p in staged.items()}
            for record in input_bam.fetch(until_eof=True):
                rg = record.get_tag("RG") if record.has_tag("RG") else None
                half = template_half(library, rg, record.query_name)
                halves[half].write(record)
                counts[half] += 1
        published = []
        try:
            for half, path in destinations.items():
                os.link(staged[half], path)
                published.append(half)
        except OSError:
            for half in published:
                path = Path(destinations[half])
                if path.exists() and path.samefile(staged[half]):
                    path.unlink()
            raise
    return counts
