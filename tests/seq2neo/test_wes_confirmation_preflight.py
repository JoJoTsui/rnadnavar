from pathlib import Path
import gzip
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from wes_confirmation_preflight import paired_snv_counts, scan


@pytest.mark.parametrize("formats,normal,tumor,result", [
    (["GT", "AD"], ["0/1", "9,2"], ["0/1", "2,8"], ((9, 2), (2, 8))),
    (["AD"], ["9,0"], ["2,8"], ((9, 0), (2, 8))),
    (["AD"], ["0,0"], ["2,8"], None),
    (["AD"], ["."], ["2,8"], None),
    (["AD"], ["2,３"], ["2,8"], None),
    (["AD"], ["2,3,4"], ["2,8"], None),
    (["AD", "AD"], ["2,3", "7,6"], ["2,8", "1,9"], None),
    (["GT", "AD"], ["0/1"], ["0/1", "2,8"], None),
])
def test_observed_ad_contract(formats, normal, tumor, result):
    assert paired_snv_counts(formats, normal, tumor) == result


def test_scan_preserves_normal_alt_and_uses_declared_roles(tmp_path):
    path = tmp_path / "paired.vcf.gz"
    with gzip.open(path, "wt") as stream:
        stream.write(
            "##normal_sample=S_DN\n##tumor_sample=S_DT\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_DT\tS_DN\n"
            "chr2\t1\t.\tA\tG\t.\tPASS\t.\tAD\t3,9\t20,2\n"
            "chr2\t2\t.\tC\tT\t.\tnormal_artifact\t.\tAD\t4,8\t17,3\n"
            "chr2\t3\t.\tA\tC\t.\tPASS\t.\tAD\t1,11\t.\n"
        )
    observed = scan(path, "S_DN", "S_DT")
    assert observed["normal_alt_also_observed"] == 2
    assert observed["pass_normal_alt_also_observed"] == 1
    assert observed["missing_or_noninformative_paired_ad"] == 1
    with pytest.raises(ValueError, match="role binding"):
        scan(path, "S_DT", "S_DN")


def test_scan_rejects_reusing_one_sample_for_both_roles(tmp_path):
    path = tmp_path / "ambiguous.vcf.gz"
    with gzip.open(path, "wt") as stream:
        stream.write(
            "##normal_sample=S\n##tumor_sample=S\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\tS\n"
        )
    with pytest.raises(ValueError, match="role binding"):
        scan(path, "S", "S")
