"""Classify archived normal support for the Germline-disagreement audit."""


def normal_support_bin(counts):
    """Describe model-visible support without interpreting biological class."""
    if len(counts) != 4 or any(type(item) is not int or item < 0 for item in counts):
        raise ValueError("expected four nonnegative integer counts")
    depth, ref, alt, other = counts
    if ref + alt + other > depth:
        raise ValueError("observed alleles exceed the native read depth")
    if depth == 0:
        return "no_coverage"
    if depth < 20:
        return "shallow_lt20"
    if alt == 0:
        return "covered_zero_alt"
    if alt < 3:
        return "covered_alt_lt3"
    if 5 * alt < depth:
        return "covered_alt_ge3_low_fraction"
    return "covered_alt_ge3_higher_fraction"
