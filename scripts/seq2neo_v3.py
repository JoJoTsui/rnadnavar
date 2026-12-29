"""Assign one support tier per verified v5 allele. Only later choose a training arm."""

from typing import NamedTuple

PROTOCOL_SHA = "ec59006115b221e5b32d30ca6b5819a449e47a7646041ba01b1bb764a1f1e2d9"


class Decision(NamedTuple):
    tier: str
    failure: str = "."

    def reason(self, assisted: bool) -> str:
        if not assisted and self.tier.startswith("RNA_"):
            return "RNA_DEPENDENT"
        return self.failure


def _hold(reason: str) -> Decision:
    return Decision("HOLD", reason)


def _transcribed(r: dict, *, strong: bool = False) -> bool:
    alt = r.get("rna_hq_alt") or 0
    exact = r.get("r_exact8") or 0
    if min(alt, exact) < 2:
        return False
    mixed = r["rna_mixed_alt"]
    if 10 * mixed > r["rna_templates"] or 2 * mixed > r["rna_focal"]:
        return False
    return not strong or (min(alt, exact) >= 3 and 10 <= r["rna_hq"] <= 10 * alt)


def _germline(r: dict) -> Decision:
    if (
        r["caller"] != "GERMLINE"
        or (r["gq"] or 0) < 30
        or (r["dp"] or 0) < 20
        or (r["ad_sum"] or 0) < 20
        or (r["ad_alt"] or 0) < 3
    ):
        return _hold("GERMLINE_NATIVE")
    if r["n_hq"] < 12 or r["n_hq_alt"] < 4 or 20 * r["n_focal"] < 3 * r["n_templates"]:
        return _hold("GERMLINE_NORMAL")
    if (r["t_exact3"] or 0) < 2 or (r["n_exact3"] or 0) < 2:
        return _hold("GERMLINE_WINDOWS")
    supported = all(
        r[lib + "_clean_alt_templates"] >= 2
        or (r[lib + "_local_near8"] or 0) >= 2
        or (r[lib + "_exact8"] or 0) >= 4
        for lib in ("t", "n")
    )
    if not supported and not (
        r["kind"] == "SNV"
        and min(r["t_exact3"], r["n_exact3"]) >= 5
        and min(r["t_local_near3"] or 0, r["n_local_near3"] or 0) >= 3
        and min(r["t_unique_fragments"], r["n_starts"]) >= 3
    ):
        return _hold("GERMLINE_ALIGNMENT")
    if r["t_hq_alt"] >= 3 and r["t_paired_orientation_min"] >= 1:
        return Decision("DNA_GERMLINE")
    if (
        (r["t_hq_alt"] < 5 or r["t_hq"] < 20)
        and r["n_hq"] >= 20
        and r["n_hq_alt"] >= 5
        and 5 * r["n_focal"] >= r["n_templates"]
        and _transcribed(r, strong=True)
    ):
        return Decision("RNA_GERMLINE")
    return _hold("GERMLINE_TUMOR")


def _somatic(r: dict, tumor_noise: int, normal_noise: int) -> Decision:
    if (
        r["caller"] not in ("PASS", "RefCall")
        or (r["dp"] or 0) < 10
        or (r["ad_sum"] or 0) < 10
        or (r["ad_alt"] or 0) < 2
    ):
        return _hold("SOMATIC_NATIVE")
    trace = (
        r["n_focal"] == 1
        and r["n_templates"] >= 50
        and r["t_hq_alt"] * r["n_templates"] >= 4 * r["t_hq"]
    )
    if (
        r["n_hq"] < 20
        or r["n_hq_alt"] != 0
        or r["n_mixed_alt"] != 0
        or (r["n_focal"] != 0 and not trace)
        or r["n_exact3"] != 0
        or r["n_exact8"] != 0
    ):
        return _hold("SOMATIC_NORMAL")
    if (r["t_exact3"] or 0) < 2 or (r["t_exact8"] or 0) < 2 or (r["s8_spans"] or 0) < 2:
        return _hold("SOMATIC_LOCAL_SPANS")

    quiet = r["n_focal"] == tumor_noise == normal_noise == 0
    if r["t_hq_alt"] == 2 and (not quiet or r["s8_both"] < 1):
        return _hold("WEAK_TUMOR")
    if not r["pass_count"]:
        return _hold("SOMATIC_CALLERS")
    if r["pass_count"] == 1:
        if (
            not quiet
            or min(r["dp"], r["ad_sum"], r["t_hq"]) < 20
            or r["ad_alt"] < 3
            or r["t_hq_alt"] < 4
            or r["t_clean_alt_templates"] < 2
            or r["t_exact8"] < 3
            or r["s8_both"] < 1
        ):
            return _hold("SINGLE_VOTE_SUPPORT")
        if r["caller"] == "PASS" and r["dna_primary"]:
            return Decision("DNA_SINGLE")
        if r["caller"] == "RefCall" and _transcribed(r, strong=True):
            return Decision("RNA_SOMATIC")
        return _hold("SINGLE_VOTE_SOURCE")
    clean = r["t_clean_alt_templates"] >= 2 or (r["t_local_near8"] or 0) >= 2
    strong = (
        r["pass_count"] == 3
        and r["t_hq_alt"] >= 5
        and r["s8_plain"] >= 5
        and r["n_focal"] == 0
    )
    if not (clean or strong):
        return _hold("SOMATIC_ALIGNMENT")
    if r["t_paired_orientation_min"] < 1:
        if clean and tumor_noise == r["n_focal"] == 0 and _transcribed(r, strong=True):
            return Decision("RNA_SOMATIC")
        return _hold("ORIENTATION")
    if r["dna_primary"]:
        return Decision("DNA_SOMATIC")
    if _transcribed(r):
        return Decision("RNA_SOMATIC")
    return _hold("RNA_RESCUE")


def select(r: dict) -> Decision:
    """The caller validates the v2 partition, allele order and repeat guard first."""
    if r["label"] not in ("S", "G") or r["v2"] not in ("KEEP", "HOLD"):
        raise ValueError("Unexpected source label or v2 decision")
    if r["guard"] != ".":
        return _hold(r["guard"])
    if r["old_multi"] is not False:
        return _hold("MULTIALLELIC")
    if r["v2"] == "KEEP":
        return Decision("V2")
    if r["t_hq"] < 10 or r["t_hq_alt"] < 2 or r["t_unique_fragments"] < 2:
        return _hold("TUMOR_TEMPLATES")
    t = r["t_competing"] + r["t_mixed_alt"]
    n = r["n_competing"] + r["n_mixed_alt"]
    if 10 * t > r["t_templates"] or 2 * t > r["t_focal"]:
        return _hold("TUMOR_CONFLICT")
    if 10 * n > r["n_templates"] or (r["label"] == "G" and 2 * n > r["n_focal"]):
        return _hold("NORMAL_CONFLICT")
    if r["label"] == "S":
        return _somatic(r, t, n)
    return _germline(r)
