"""Describe coordinate families for actual paired-end read templates."""


def unclipped_five_prime(read):
    """Return the 0-based 5-prime coordinate including terminal S/H clipping."""
    cigar = reversed(read.cigartuples) if read.is_reverse else read.cigartuples
    clips = 0
    for operation, length in cigar:
        if operation not in (4, 5):  # SAM soft and hard clips
            break
        clips += length
    if read.is_reverse:
        return read.reference_end - 1 + clips
    return read.reference_start - clips


def fragment_signature(reads, library_scope):
    """Return both strand-aware ends of an unambiguous reciprocal primary pair."""
    records = tuple(reads)
    if len(records) != 2 or library_scope is None:
        return None
    first, second = records
    if any(
        not read.is_paired
        or read.is_unmapped
        or read.mate_is_unmapped
        or read.is_secondary
        or read.is_supplementary
        or not read.cigartuples
        or read.reference_id < 0
        or read.reference_start < 0
        or read.reference_end is None
        or read.reference_end <= read.reference_start
        for read in records
    ):
        return None
    if {(read.is_read1, read.is_read2) for read in records} != {(True, False), (False, True)}:
        return None
    if (
        not first.query_name
        or first.query_name == "*"
        or first.query_name != second.query_name
        or first.reference_id != second.reference_id
        or first.is_reverse == second.is_reverse
        or first.next_reference_id != second.reference_id
        or second.next_reference_id != first.reference_id
        or first.next_reference_start != second.reference_start
        or second.next_reference_start != first.reference_start
        or first.mate_is_reverse != second.is_reverse
        or second.mate_is_reverse != first.is_reverse
    ):
        return None
    ends = tuple(sorted((unclipped_five_prime(read), read.is_reverse) for read in records))
    return library_scope, first.reference_id, ends
