"""Batched template observations for human cancer WES SNVs (ticket U2a).

Parity source of truth is ``review_wes_alt2_templates.template_observations``:
this module only changes *how* the loci are fetched, never the policy.  It is
a screening feature batch, not a model-feature replay and not a labeler.
"""

from bisect import bisect_left
from collections import defaultdict

import pysam

from review_wes_alt2_templates import (
    BASES,
    END_BASES,
    EXCLUDED_FLAGS,
    MIN_BASEQ,
    MIN_MAPQ,
)

MAX_BLOCK_SPAN = 65536


def _blocks(positions, max_gap):
    """Yield lists of positions, each bounded by max_gap and MAX_BLOCK_SPAN."""
    block = []
    for pos in positions:
        if block and (
            pos - block[-1] > max_gap or pos - block[0] + 1 > MAX_BLOCK_SPAN
        ):
            yield block
            block = []
        block.append(pos)
    if block:
        yield block


def _target_pairs(read, block, targets):
    """Yield the aligned pairs intersecting sorted candidate positions."""
    cigar = read.cigartuples
    if any(op not in (0, 1, 2, 3, 4, 5, 7, 8) for op, _ in cigar):
        yield from ((q, r) for q, r in read.get_aligned_pairs(matches_only=True) if r in targets)
        return
    ref = read.reference_start
    query = 0
    for op, length in cigar:
        if op in (0, 7, 8):
            left = bisect_left(block, ref)
            right = bisect_left(block, ref + length, lo=left)
            for pos in block[left:right]:
                yield query + pos - ref, pos
            ref += length
            query += length
        elif op in (1, 4):
            query += length
        elif op in (2, 3):
            ref += length


def iter_template_observations(bam, chrom, positions, max_gap=2048):
    """Yield ``(pos, observations)`` for each zero-based position, in order.

    ``positions`` is a sorted unique iterable.  ``observations`` is the
    old-compatible mapping ``(sample, template) -> list of observation
    tuples`` ``(base, flag & 0xC0, is_reverse, is_terminal, has_soft_clip)``,
    in indexed fetch order, as in the per-locus function.
    """
    for block in _blocks(sorted(set(positions)), max_gap):
        targets = set(block)
        found = {pos: defaultdict(list) for pos in block}
        for read in bam.fetch(chrom, block[0], block[-1] + 1):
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
            hits = []
            for query, ref in _target_pairs(read, block, targets):
                if qualities[query] < MIN_BASEQ:
                    continue
                base = sequence[query]
                if base not in BASES:
                    continue
                hits.append((ref, query, base))
            if not hits:
                continue
            name = read.query_name
            if not name or name == "*":
                raise ValueError(
                    "accepted alignment has a missing query name at "
                    f"{chrom}:{hits[0][0] + 1}"
                )
            group = read.get_tag("RG") if read.has_tag("RG") else None
            key = (group, name)
            flag_bits = read.flag & 0xC0
            reverse = read.is_reverse
            soft = any(op == pysam.CSOFT_CLIP for op, _ in read.cigartuples)
            last = len(sequence) - 1
            for ref, query, base in hits:
                found[ref][key].append(
                    (
                        base,
                        flag_bits,
                        reverse,
                        min(query, last - query) < END_BASES,
                        soft,
                    )
                )
        for pos in block:
            yield pos, found[pos]
