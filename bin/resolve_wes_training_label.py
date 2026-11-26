"""Resolve exact-allele labels from verified evidence and the release policy."""

from apply_three_class_labels import decide_label as original_nomination

POLICY = "seq2neo_training_label_admission_v1"
LABELS = {"Somatic", "Germline", "Reference"}
VERIFIED_ROUTES = {
    "constitutional_genotype": "Germline",
    "paired_callable_reference": "Reference",
    "focal_artifact_with_reference_evidence": "Reference",
    "orthogonal_tumor_with_normal_exclusion": "Somatic",
}


def resolve_training_label(*, baseline, native, frozen_target=None, verified_routes=(),
                           conflict=False, fit_verified=False, novelty_verified=False,
                           feature_verified=False, indel=False, haplotype_verified=False):
    """Accept route claims only from a verified exact-allele evidence adapter."""
    if frozen_target is not None and frozen_target not in LABELS:
        raise ValueError("invalid frozen training target")
    routes = sorted(set(verified_routes))
    if any(route not in VERIFIED_ROUTES for route in routes):
        raise ValueError("unknown verified evidence route")
    nomination, _ = original_nomination(baseline, native)
    proven = {VERIFIED_ROUTES[route] for route in routes}
    proposed = proven | {nomination} if nomination != "NoConsensus" else proven
    disagreement = len(proposed) > 1 or (
        frozen_target is not None and proposed and frozen_target not in proposed
    )

    def result(target, status, reason):
        return {"policy": POLICY, "target": target, "status": status, "reason": reason,
                "original_nomination": nomination, "verified_routes": routes}

    if frozen_target is not None:
        reason = "frozen_label_disagreement" if conflict or disagreement else "frozen_label_preserved"
        return result(frozen_target, "frozen", reason)
    if conflict or disagreement:
        return result(None, "masked", "class_or_evidence_conflict")
    if not proven:
        return result(None, "masked", "no_verified_evidence_route")
    if not all(gate is True for gate in (fit_verified, novelty_verified, feature_verified)):
        return result(None, "masked", "fit_novelty_or_feature_not_verified")
    if indel and haplotype_verified is not True:
        return result(None, "masked", "indel_haplotype_not_verified")
    target, = proven
    return result(target, "supervised", "verified_route_compatible_with_original_policy")
