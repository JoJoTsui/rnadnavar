"""Measure non-reused shallow exposure opportunities in the approved cache."""

from collections import defaultdict

from audit_wes_support_overlap import support_stratum


def exposure_capacity(positives, references):
    """Count possible one-positive, two-Reference blocks in each exact support cell."""
    seen = set()
    patient_by_sample = {}
    positive_groups = defaultdict(list)
    reference_groups = defaultdict(list)

    for rows, groups in ((positives, positive_groups), (references, reference_groups)):
        for row in rows:
            sample = row["sample_id"]
            patient = row["patient_id"]
            key = tuple(row["key"])
            identity = sample, key
            if identity in seen:
                raise ValueError(f"duplicate exact sample allele: {identity!r}")
            seen.add(identity)
            if patient_by_sample.setdefault(sample, patient) != patient:
                raise ValueError(f"conflicting patient for sample: {sample!r}")
            band = support_stratum(row)
            if band is not None:
                groups[(sample, key[0], *band)].append(key)

    cells = []
    for sample, chrom, tumor_band, normal_band in sorted(positive_groups):
        group = sample, chrom, tumor_band, normal_band
        positive_keys = sorted(positive_groups[group])
        reference_keys = sorted(reference_groups[group])
        cells.append({
            "sample_id": sample,
            "patient_id": patient_by_sample[sample],
            "chrom": chrom,
            "tumor_depth_band": tumor_band,
            "normal_depth_band": normal_band,
            "positive_keys": positive_keys,
            "reference_keys": reference_keys,
            "possible_blocks": min(len(positive_keys), len(reference_keys) // 2),
        })
    return cells
