"""Explain candidate-center observations that fail the encoder read policy."""


def omission_reason(quality_result, query_position, query_length, usable, *, flank=5):
    """Return the first native preparation boundary for a center observation."""
    accepted, reason = quality_result
    if not accepted:
        return reason
    if query_position is None:
        return "center_coordinate_unavailable"
    if min(query_position, query_length - 1 - query_position) < flank:
        return "insufficient_query_flank"
    if not usable:
        return "center_invalid"
    return "eligible"


def compare_read_views(candidate_alt, precap_alt, candidate_matches, precap_matches, reasons):
    """Attribute ALT changes only when both archived counts reconcile."""
    if not (candidate_matches and precap_matches):
        return "unresolved_archive_parity"
    if (any(n < 0 for n in reasons.values()) or sum(reasons.values()) != candidate_alt
            or reasons.get("eligible", 0) != precap_alt):
        return "unresolved_alt_delta"
    if candidate_alt == precap_alt:
        return "equal_alt_counts"
    removed = sum(v for k, v in reasons.items() if k != "eligible")
    if candidate_alt > precap_alt and candidate_alt - precap_alt == removed:
        return "explained_encoder_exclusion"
    return "unresolved_alt_delta"
