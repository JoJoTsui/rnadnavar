from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_cross_chromosome_exposure import allocate_blocks, canonical_substitution, select_nominees


def variant(chrom, pos, ref="C", alt="A", sample="sample", tumor_depth=25, normal_depth=39):
    return {
        "sample_id": sample,
        "key": [chrom, pos, ref, alt],
        "tumor_depth": tumor_depth,
        "normal_depth": normal_depth,
    }


def test_strand_collapsed_substitution():
    assert canonical_substitution("C", "A") == canonical_substitution("G", "T") == "C>A"
    for allele in (("C", "C"), ("A", "AT"), ("G", "N")):
        with pytest.raises(ValueError):
            canonical_substitution(*allele)


def test_nominations_preserve_sample_normal_band_and_type_before_cap():
    anchor = variant("chr2", 10)
    first = variant("chr3", 20, "G", "T")
    second = variant("chr4", 30, tumor_depth=26)
    candidates = [
        second, variant("chr2", 100), first, variant("chr3", 21, normal_depth=40),
        variant("chr3", 22, alt="T"), variant("chr3", 23, sample="other"),
        first.copy(),
    ]
    assert select_nominees(anchor, candidates, 1) == (2, [first])
    assert select_nominees(anchor, list(reversed(candidates)), 2) == (2, [first, second])


def test_blocks_cannot_reuse_anchor_or_alternative_reference_loci():
    a = ("s", "chr2", 1, "C", "T")
    b = ("s", "chr5", 1, "C", "T")
    r = ("s", "chr3", 1, "C", "T")
    r_other = ("s", "chr3", 1, "C", "G")
    z = ("s", "chr3", 2, "C", "T")
    q = ("s", "chr4", 1, "C", "T")
    p = ("s", "chr4", 2, "C", "T")
    assert allocate_blocks({a: [r, z], b: [a, r_other, q, p]}) == {a: (r, z), b: (q, p)}


def test_incomplete_block_leaves_its_candidate_available():
    sparse = ("s", "chr2", 1, "C", "T")
    ready = ("s", "chr5", 1, "C", "T")
    x = ("s", "chr3", 1, "C", "T")
    y = ("s", "chr4", 1, "C", "T")
    assert allocate_blocks({sparse: [x], ready: [x, y]}) == {ready: (x, y)}


def test_exact_tumor_band_is_default_and_broad_view_is_explicit():
    anchor = variant("chr2", 10, tumor_depth=29)
    same = variant("chr3", 20, tumor_depth=27)
    different = variant("chr3", 21, tumor_depth=30)
    assert select_nominees(anchor, [same, different]) == (1, [same])
    assert select_nominees(anchor, [same, different], exact_tumor_band=False) == (2, [different, same])


def test_same_chromosome_comparator_excludes_cross_chromosome_candidates():
    anchor = variant("chr2", 10)
    same, cross = variant("chr2", 20), variant("chr3", 20)
    assert select_nominees(anchor, [cross, same], same_chromosome=True) == (1, [same])
