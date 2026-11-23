"""Assign disjoint Reference controls for a matched depth-transfer preflight."""


def allocate_transfer_blocks(frames):
    """Allocate complete same-band and adjacent-band pairs in frozen order."""
    global_reserved = {anchor[:3] for anchor in frames}
    allocated = {}

    ordered_anchors = sorted(
        frames.items(),
        key=lambda item: (
            min(len(item[1][0]), len(item[1][1])),
            item[0],
        ),
    )

    for anchor, (same_band, adjacent_band) in ordered_anchors:
        same_reference = next(
            (
                reference
                for reference in same_band
                if reference[:3] not in global_reserved
            ),
            None,
        )
        if same_reference is None:
            continue

        adjacent_reference = next(
            (
                reference
                for reference in adjacent_band
                if reference[:3] not in global_reserved
                and reference[:3] != same_reference[:3]
            ),
            None,
        )

        if adjacent_reference is None:
            continue

        allocated[anchor] = (same_reference, adjacent_reference)
        global_reserved.add(same_reference[:3])
        global_reserved.add(adjacent_reference[:3])

    return allocated
