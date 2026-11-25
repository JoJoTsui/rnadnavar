"""Verify exact consensus/caller candidate counts on sequential VCF inputs."""

import csv
import gzip
from pathlib import Path
import shutil
import sys

import pytest


sys.path.insert(0, str(Path(__file__).parents[1] / "bin"))
try:
    from census_wes_supplement_sources import query, scan, sha
finally:
    sys.path.pop(0)


BCFTOOLS = shutil.which("bcftools")
HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##FILTER=<ID=NoConsensus,Description="Unresolved">
##FILTER=<ID=Somatic,Description="Approved tumor">
##FILTER=<ID=Reference,Description="Approved reference">
##FILTER=<ID=Germline,Description="Approved germline">
##FILTER=<ID=RefCall,Description="Caller reference">
##FILTER=<ID=GERMLINE,Description="Caller germline">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depth">
"""


@pytest.mark.skipif(not BCFTOOLS, reason="bcftools not installed")
def test_scan_exact_union_without_indexes(tmp_path):
    workflow = tmp_path / "workflow.vcf"
    caller = tmp_path / "caller.vcf"
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    workflow.write_text(HEADER + columns + "\n"
                        "chr1\t10\t.\tA\tT,C\t.\tNoConsensus\t.\n"
                        "chr1\t13\t.\tA\tG\t.\tSomatic\t.\n")
    caller.write_text(HEADER + columns + "\tFORMAT\tT\n"
                      "chr1\t10\t.\tA\tC\t.\tRefCall\t.\tDP:AD\t24:22,2\n"
                      "chr1\t10\t.\tA\tC\t.\tGERMLINE\t.\tDP:AD\t20:15,5\n"
                      "chr1\t11\t.\tAT\tA\t.\tRefCall\t.\tDP:AD\t30:27,3\n"
                      "chr1\t12\t.\tA\tC\t.\tRefCall;GERMLINE\t.\tDP:AD\t30:27,3\n"
                      "chr1\t13\t.\tA\tG\t.\tGERMLINE\t.\tDP:AD\t10:9,1\n")
    task = {"canonical_alias": "synthetic", "candidate_vcf": str(workflow), "ds_input": str(caller),
            "vcf_hashes": [sha(workflow), sha(caller)]}
    receipt = scan(task, tmp_path, BCFTOOLS)
    assert receipt["rows"] == 4 and receipt["other"] == {"approved_workflow_collision": 1}
    with gzip.open(tmp_path / receipt["catalog"], "rt", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["pos"], row["alt"]) for row in rows] == [("10", "C"), ("10", "T"), ("11", "A"), ("13", "G")]
    assert rows[0]["caller_filter_dp_ad"] == "GERMLINE:20:5,RefCall:24:2"
    assert scan(task, tmp_path, BCFTOOLS)["catalog_sha256"] == receipt["catalog_sha256"]


@pytest.mark.skipif(not BCFTOOLS, reason="bcftools not installed")
def test_unsorted_query_fails(tmp_path):
    path = tmp_path / "unsorted.vcf"
    path.write_text(HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\t11\t.\tA\tT\t.\tNoConsensus\t.\n"
                    "chr1\t10\t.\tA\tT\t.\tNoConsensus\t.\n")
    with pytest.raises(ValueError, match="unsorted"):
        list(query(path, False, BCFTOOLS))
