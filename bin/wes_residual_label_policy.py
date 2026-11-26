"""Weak Germline adjudication for one normalized residual allele."""

MIN_GQ = 30
MIN_DEPTH = 20


def decide(*, verified_blood, donor_match, balanced_normal, genotype, gq,
           depth, archived_somatic):
    """Return a target only with matched-blood ALT evidence and no archive conflict."""
    if archived_somatic is True:
        return None, "archived_somatic_conflict"
    if archived_somatic is not False:
        return None, "archived_somatic_state_unknown"
    for passed, reason in (
        (verified_blood, "blood_normal_not_verified"),
        (donor_match, "donor_mismatch"),
        (balanced_normal, "balanced_normal_not_supported"),
    ):
        if passed is not True:
            return None, reason
    if not genotype:
        return None, "genotype_missing"
    if not isinstance(genotype, str) or genotype.replace("|", "/") not in {"0/1", "1/0", "1/1"}:
        return None, "genotype_not_exact_alt"
    if type(gq) is not int:
        return None, "gq_not_integer"
    if type(depth) is not int:
        return None, "depth_not_integer"
    if gq < MIN_GQ:
        return None, "gq_below_threshold"
    if depth < MIN_DEPTH:
        return None, "depth_below_threshold"
    return "Germline", "verified_germline_evidence_complete"
