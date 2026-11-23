"""Utilities for selecting and allocating cross-chromosome variant references."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any


__all__ = ["canonical_substitution", "select_nominees", "allocate_blocks"]


def canonical_substitution(ref: str, alt: str) -> str:
    """Return an SNV substitution oriented around a pyrimidine reference base."""
    if (
        not isinstance(ref, str)
        or not isinstance(alt, str)
        or len(ref) != 1
        or len(alt) != 1
        or ref not in "ACGT"
        or alt not in "ACGT"
    ):
        raise ValueError("ref and alt must be single uppercase A/C/G/T bases")
    if ref == alt:
        raise ValueError("ref and alt must differ")

    complement = {"A": "T", "C": "G", "G": "C", "T": "A"}
    if ref in "CT":
        return f"{ref}>{alt}"
    return f"{complement[ref]}>{complement[alt]}"


def _variant_key(variant: Mapping[str, Any]) -> tuple[Any, Any, Any, Any]:
    chrom, pos, ref, alt = variant["key"]
    return chrom, pos, ref, alt


def select_nominees(
    anchor: Mapping[str, Any],
    references: Sequence[Mapping[str, Any]],
    limit: int = 32,
    *,
    exact_tumor_band: bool = True,
    same_chromosome: bool = False,
) -> tuple[int, list[Mapping[str, Any]]]:
    """Rank same-aliquot References under the requested chromosome and depth rules."""
    if type(limit) is not int or limit < 0:
        raise ValueError("limit must be a non-negative integer")
    anchor_chrom, _, anchor_ref, anchor_alt = _variant_key(anchor)
    anchor_canonical = canonical_substitution(anchor_ref, anchor_alt)
    anchor_sample = anchor["sample_id"]
    anchor_tumor_depth = anchor["tumor_depth"]
    anchor_normal_depth = anchor["normal_depth"]

    eligible: list[tuple[tuple[Any, ...], Mapping[str, Any]]] = []
    for reference in references:
        if reference.get("sample_id") != anchor_sample:
            continue

        chrom, pos, ref, alt = _variant_key(reference)
        if (chrom == anchor_chrom) != same_chromosome:
            continue

        try:
            reference_canonical = canonical_substitution(ref, alt)
        except ValueError:
            continue
        if reference_canonical != anchor_canonical:
            continue

        normal_depth = reference["normal_depth"]
        if normal_depth < 20 or (normal_depth >= 40) != (anchor_normal_depth >= 40):
            continue

        tumor_depth = reference["tumor_depth"]
        if exact_tumor_band and (tumor_depth >= 30) != (anchor_tumor_depth >= 30):
            continue
        sort_key = (
            abs(tumor_depth - anchor_tumor_depth),
            abs(normal_depth - anchor_normal_depth),
            (chrom, pos, ref, alt),
        )
        eligible.append((sort_key, reference))

    eligible.sort(key=lambda item: item[0])

    unique_references: list[Mapping[str, Any]] = []
    seen_loci: set[tuple[Any, Any, Any]] = set()
    for _, reference in eligible:
        chrom, pos, _, _ = _variant_key(reference)
        locus = (reference["sample_id"], chrom, pos)
        if locus in seen_loci:
            continue
        seen_loci.add(locus)
        unique_references.append(reference)

    total_unique_loci = len(unique_references)
    return total_unique_loci, unique_references[:limit]


def allocate_blocks(
    eligible: Mapping[tuple[Any, ...], Sequence[tuple[Any, ...]]],
) -> dict[tuple[Any, ...], tuple[tuple[Any, ...], tuple[Any, ...]]]:
    """Allocate disjoint pairs of reference loci to anchors."""
    anchor_loci = {
        (anchor[0], anchor[1], anchor[2])
        for anchor in eligible
    }
    used_reference_loci: set[tuple[Any, Any, Any]] = set()
    result: dict[
        tuple[Any, ...], tuple[tuple[Any, ...], tuple[Any, ...]]
    ] = {}

    ordered_anchors = sorted(eligible, key=lambda anchor: (len(eligible[anchor]), anchor))

    for anchor in ordered_anchors:
        selected: list[tuple[Any, ...]] = []
        selected_loci = set()
        for reference in eligible[anchor]:
            locus = (reference[0], reference[1], reference[2])
            if locus in anchor_loci or locus in used_reference_loci or locus in selected_loci:
                continue

            selected.append(reference)
            selected_loci.add(locus)
            if len(selected) == 2:
                break

        if len(selected) == 2:
            used_reference_loci.update(selected_loci)
            result[anchor] = (selected[0], selected[1])

    return result
