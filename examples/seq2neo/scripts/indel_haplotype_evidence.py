"""Collect exact candidate-window haplotypes from paired DNA templates."""

from bisect import bisect_left
from collections import Counter, defaultdict

from indel_cigar_anchors import query_bounds
from review_wes_alt2_templates import BASES, EXCLUDED_FLAGS, MIN_BASEQ, MIN_MAPQ

WINDOW_FLANK = 8
MAX_WINDOW_BLOCK = 65536
MAX_WINDOW_GAP = 2048


def make_window(fasta, chrom, position, ref, alt):
    """Return bounded GRCh38 positions and the expected reference and ALT sequences."""
    offset = position - 1
    start, end = offset - WINDOW_FLANK, offset + len(ref) + WINDOW_FLANK
    if start < 0 or end > fasta.get_reference_length(chrom):
        return None
    reference = fasta.fetch(chrom, start, end).upper()
    if reference[WINDOW_FLANK:WINDOW_FLANK + len(ref)] != ref:
        raise ValueError(f"reference mismatch for {chrom}:{position}")
    if set(reference) - BASES or set(alt) - BASES:
        return None
    alternative = reference[:WINDOW_FLANK] + alt + reference[WINDOW_FLANK + len(ref):]
    return start, end, reference, alternative


def _window_blocks(windows):
    block = []
    for window in sorted(set(windows)):
        start, end = window
        if block and (start - block[-1][0] > MAX_WINDOW_GAP or end - block[0][0] > MAX_WINDOW_BLOCK):
            yield block
            block = []
        block.append(window)
    if block:
        yield block


def iter_window_haplotypes(bam, chrom, windows):
    """Yield per-window sequence counts and discordant-template counts."""
    for block in _window_blocks(windows):
        observations = {window: defaultdict(set) for window in block}
        starts = [window[0] for window in block]
        for read in bam.fetch(chrom, starts[0], max(w[1] for w in block)):
            if (
                read.flag & EXCLUDED_FLAGS
                or not read.is_paired
                or not read.is_proper_pair
                or read.mate_is_unmapped
                or read.mapping_quality < MIN_MAPQ
                or not read.cigartuples
            ):
                continue
            sequence, quality = read.query_sequence, read.query_qualities
            if not sequence or quality is None:
                continue
            first = bisect_left(starts, read.reference_start)
            last = bisect_left(starts, read.reference_end, lo=first)
            for i in range(first, last):
                start, end = block[i]
                if end > read.reference_end:
                    continue
                bounds = query_bounds(read.cigartuples, read.reference_start, start, end)
                if bounds is None:
                    continue
                left, right = bounds
                bases = sequence[left:right]
                if len(bases) != right - left or min(quality[left:right]) < MIN_BASEQ or set(bases) - BASES:
                    continue
                if not read.query_name or read.query_name == "*":
                    raise ValueError(f"missing template identity at {chrom}:{start + 1}")
                group = read.get_tag("RG") if read.has_tag("RG") else None
                observations[start, end][group, read.query_name].add(bases)
        for window, templates in observations.items():
            counts = Counter(next(iter(seqs)) for seqs in templates.values() if len(seqs) == 1)
            yield window, counts, len(templates) - sum(counts.values())


def summarize_haplotypes(sequence_counts, ambiguous, reference, alternative):
    """Classify exact sequence support and count competing templates."""
    ref = sequence_counts[reference]
    alt = sequence_counts[alternative]
    return {"ref": ref, "alt": alt, "other": sum(sequence_counts.values()) - ref - alt,
            "ambiguous": ambiguous}
