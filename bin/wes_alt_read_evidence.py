"""Summarize focal ALT read evidence without treating reads as fragments."""

import numpy as np


def alt_read_evidence(modality, alt_code, center):
    """Return descriptive read metrics at the supplied focal index."""
    selected = (modality["allele_support"] == alt_code) & modality["position_mask"][:, center].astype(bool)
    count = int(np.count_nonzero(selected))
    if count == 0:
        return {"reads": 0, "median_mq": None, "median_focal_bq": None,
                "both_strands": None, "flank_mismatch_fraction": None, "median_abs_insert": None}
    mask = modality["position_mask"][selected].astype(bool)
    mask[:, center] = False
    flank = int(mask.sum())
    mismatches = int(np.count_nonzero(modality["differs_ref"][selected].astype(bool) & mask))
    return {
        "reads": count,
        "median_mq": float(np.median(modality["mapping_quality"][selected])),
        "median_focal_bq": float(np.median(modality["base_quality"][selected, center])),
        "both_strands": len(np.unique(modality["strand"][selected])) == 2,
        "flank_mismatch_fraction": mismatches / flank if flank else None,
        "median_abs_insert": float(np.median(np.abs(modality["insert_size"][selected].astype(np.int64)))),
    }
