"""Measure corrected-depth overlap within a fixed model-support cell."""


CORRECTED_BANDS = ("below_20", "20_39", "40_plus")


def corrected_band(depth):
    """Assign a native corrected depth, independently of model input depth."""
    if type(depth) is not int or depth < 0:
        raise ValueError("corrected depth must be a nonnegative integer")
    if depth < 20:
        return "below_20"
    if depth < 40:
        return "20_39"
    return "40_plus"


def native_depth_capacity(cell, positive_depths, reference_depths):
    """Count non-reused blocks from native-eligible rows in each corrected band."""
    positives = {tuple(key) for key in cell["positive_keys"]}
    references = {tuple(key) for key in cell["reference_keys"]}
    if len(positives) != len(cell["positive_keys"]) or len(references) != len(cell["reference_keys"]):
        raise ValueError("duplicate allele within the model-support cell")
    if positives & references:
        raise ValueError("positive and Reference keys overlap")
    if positives != positive_depths.keys() or reference_depths.keys() - references:
        raise ValueError("native depths do not match the model-support cell")

    positive_bands = {band: [] for band in CORRECTED_BANDS}
    reference_bands = {band: [] for band in CORRECTED_BANDS}
    for depths, groups in ((positive_depths, positive_bands), (reference_depths, reference_bands)):
        for key, depth in sorted(depths.items()):
            groups[corrected_band(depth)].append(key)

    return [
        {
            "corrected_tumor_depth_band": band,
            "positive_keys": positive_bands[band],
            "reference_keys": reference_bands[band],
            "possible_blocks": min(len(positive_bands[band]), len(reference_bands[band]) // 2),
        }
        for band in CORRECTED_BANDS
    ]
