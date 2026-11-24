"""Eligibility predicates for the v3.5 distinct-template pilot."""

from typing import Any, Mapping


def benchmark_eligible(row: Mapping[str, Any]) -> bool:
    """Select a previously emitted ALT2 call with covered normal zero."""
    normal, tumor = row["normal"], row["tumor"]
    return (
        row["baseline_pass"]
        and row["corrected_alt2"]
        and row["in_scope"]
        and normal is not None
        and tumor is not None
        and normal["usable_templates"] >= 20
        and normal["alt_templates"] == 0
        and tumor["alt_templates"] >= 2
        and tumor["discordant_alt_mate_templates"] == 0
    )


def cohort_eligible(row: Mapping[str, Any]) -> bool:
    """Select covered shallow ALT2 with separate unambiguous templates."""
    tumor, normal = row["tumor_dna"], row["normal_dna"]
    return (
        tumor["corrected_depth"] is not None
        and normal["corrected_depth"] is not None
        and 20 <= tumor["corrected_depth"] <= 39
        and tumor["corrected_alt"] == 2
        and tumor["templates"]["ALT"] >= 2
        and tumor["alt_bearing"] == tumor["templates"]["ALT"]
        and tumor["mixed_ref_alt"] == 0
        and normal["corrected_depth"] >= 20
        and normal["corrected_alt"] == 0
        and normal["alt_bearing"] == 0
    )
