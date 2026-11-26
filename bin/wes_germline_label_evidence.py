"""Molecular screen for a matched-normal Germline nomination."""


def germline_evidence_reason(*, normal_depth, normal_ref, normal_alt,
                             normal_alt_orientations, tumor_depth, tumor_alt,
                             population_af):
    """Test exact template counts and population allele frequency."""
    counts = (normal_depth, normal_ref, normal_alt,
              normal_alt_orientations, tumor_depth, tumor_alt)
    if any(type(count) is not int or count < 0 for count in counts):
        return "malformed_counts"
    if (normal_alt_orientations > min(2, normal_alt)
            or normal_ref + normal_alt > normal_depth or tumor_alt > tumor_depth):
        return "malformed_counts"
    if type(population_af) not in (int, float) or not 0 <= population_af <= 1:
        return "malformed_population_af"
    if normal_depth < 20 or min(normal_ref, normal_alt) < 8:
        return "insufficient_normal_templates"
    if not 3 * normal_depth <= 10 * normal_alt <= 7 * normal_depth:
        return "normal_alt_fraction_out_of_range"
    if 10 * (normal_depth - normal_ref - normal_alt) > normal_depth:
        return "excess_other_or_ambiguous_templates"
    if normal_alt_orientations != 2:
        return "missing_normal_alt_orientation"
    if tumor_alt < 2:
        return "insufficient_tumor_alt"
    if population_af < 0.001:
        return "population_af_below_threshold"
    return "supported"
