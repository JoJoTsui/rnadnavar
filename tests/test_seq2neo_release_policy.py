"""The published BED must cover the complete union of withheld REF spans."""

import gzip

import pysam
import pytest

from scripts.seq2neo_refine_readback import verify_exclusions

LOG = (
    "chrom\tpos0\tref\talt\tlabel\tdecision\treasons\n"
    "chr2\t9\tAGT\tA\tG\tHOLD\tMULTIALLELIC\n"
    "chr2\t10\tG\tT\tS\tHOLD\tSPAN_OVERLAP\n"
    "chr2\t12\tT\tC\tG\tHOLD\tNATIVE_DEPTH\n"
    "chr2\t13\tG\tGA\tS\tKEEP\t.\n"
    "chr3\t1\tC\tT\tG\tHOLD\tGERMLINE_NORMAL\n"
)
BED = "chr2\t9\t13\nchr3\t1\t2\n"


def files(tmp_path, log=LOG, intervals=BED):
    ledger = tmp_path / "decisions.tsv.gz"
    with gzip.open(ledger, "wt") as f:
        f.write(log)
    path = tmp_path / "omissions.bed.gz"
    with pysam.BGZFile(str(path), "w", index=None) as f:
        f.write(intervals.encode())
    pysam.tabix_index(str(path), preset="bed")
    return ledger, path


def test_full_ref_union_with_an_abutting_kept_insertion(tmp_path):
    assert verify_exclusions(*files(tmp_path)) == 5


@pytest.mark.parametrize(
    "bad",
    [
        "chr2\t9\t12\nchr3\t1\t2\n",
        "chr2\t9\t14\nchr3\t1\t2\n",
        "chr2\t9\t13\n",
        "chr2\t9\t12\nchr2\t12\t13\nchr3\t1\t2\n",
        "chr2\t9\t13\nchr2\t9\t13\nchr3\t1\t2\n",
    ],
)
def test_reject_incomplete_extra_or_nonmerged_bed(tmp_path, bad):
    with pytest.raises(ValueError, match="BED"):
        verify_exclusions(*files(tmp_path, intervals=bad))


def test_reject_a_different_tabix_index(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    first.mkdir()
    second.mkdir()
    ledger, path = files(first)
    _, other = files(second, intervals="chr2\t9\t13\n")
    path.with_suffix(".gz.tbi").write_bytes(other.with_suffix(".gz.tbi").read_bytes())
    with pytest.raises(ValueError, match="BED"):
        verify_exclusions(ledger, path)


def test_no_two_retained_alts_can_overlap(tmp_path):
    log = LOG.replace("chr3\t1", "chr2\t13\tG\tT\tG\tKEEP\t.\nchr3\t1")
    with pytest.raises(ValueError, match="overlap"):
        verify_exclusions(*files(tmp_path, log))


def test_reject_substitution_mislabeled_as_indel(tmp_path):
    log = LOG.replace("AGT\tA\tG", "AGT\tGTA\tG")
    with pytest.raises(ValueError, match="SNV"):
        verify_exclusions(*files(tmp_path, log))
