from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_depth_transfer import allocate_transfer_blocks


def allele(pos, alt="A"):
    return "sample", "chr2", pos, "C", alt


def test_one_arm_cannot_reserve_a_reference():
    sparse, ready = allele(1), allele(2)
    same, adjacent = allele(3), allele(4)
    frames = {ready: ([same], [adjacent]), sparse: ([same], [])}
    assert allocate_transfer_blocks(frames) == {ready: (same, adjacent)}


def test_allocated_loci_cannot_be_reused_across_arms_or_anchors():
    a, b = allele(1), allele(2)
    first, second, third, fourth = map(allele, range(3, 7))
    frames = {
        b: ([allele(3, "G"), third], [allele(5, "T"), fourth]),
        a: ([b, first], [allele(3, "T"), second]),
    }
    assert allocate_transfer_blocks(frames) == {a: (first, second), b: (third, fourth)}
