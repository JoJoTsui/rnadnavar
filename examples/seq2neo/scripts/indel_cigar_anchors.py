"""Resolve a reference window onto query offsets using BAM CIGAR opcodes.

`reference_start` is the reference coordinate of the alignment's first
reference-consuming base (the usual BAM POS), so a leading soft clip does not
advance it.
"""


def query_bounds(cigar, reference_start, start, end):
    """Return (left, right) query offsets spanning reference anchors start..end-1.

    Offsets are zero-based indices into the read's query sequence and count
    soft-clipped bases, so ``read[left:right]`` is the window's aligned portion:
    insertions inside the window are kept, deletions inside it are dropped.
    ``left`` is inclusive, ``right`` exclusive.

    Returns None when the window cannot be resolved: an invalid interval, an
    anchor that is not a mapped base, a window intersecting a skipped region,
    or a span shorter than two query bases.

    Raises ValueError for unknown CIGAR opcodes.
    """
    if start < 0 or end <= start:
        return None
    last = end - 1
    ref = reference_start
    qpos = 0
    left = None
    right = None
    for op, length in cigar:
        if op in (0, 7, 8):  # M, =, X: query and reference advance together
            if ref <= start <= ref + length - 1:
                left = qpos + (start - ref)
            if ref <= last <= ref + length - 1:
                right = qpos + (last - ref) + 1
            ref += length
            qpos += length
        elif op in (1, 4):  # I, S: query advances, reference does not
            qpos += length
        elif op == 2:  # D: reference advances; an anchor inside it is unmapped
            if ref <= start <= ref + length - 1 or ref <= last <= ref + length - 1:
                return None
            ref += length
        elif op == 3:  # N: a skip may not intersect the requested window
            if ref <= last and start <= ref + length - 1:
                return None
            ref += length
        elif op in (5, 6):  # H, P: consume neither query nor reference
            continue
        else:
            raise ValueError("unknown CIGAR opcode: %r" % (op,))
    if left is None or right is None:
        return None
    if right - left < 2:
        return None
    return left, right
