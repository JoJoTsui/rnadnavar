from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from wes_germline_label_evidence import germline_evidence_reason


@pytest.mark.parametrize("change,reason", [
    ({}, "supported"),
    ({"normal_depth": 20, "normal_ref": 12, "normal_alt": 8}, "supported"),
    ({"normal_ref": 18, "normal_alt": 9}, "supported"),
    ({"normal_ref": 8, "normal_alt": 21}, "supported"),
    ({"normal_depth": 19, "normal_ref": 9}, "insufficient_normal_templates"),
    ({"normal_ref": 8, "normal_alt": 22}, "normal_alt_fraction_out_of_range"),
    ({"normal_ref": 16}, "excess_other_or_ambiguous_templates"),
    ({"normal_alt_orientations": 1}, "missing_normal_alt_orientation"),
    ({"normal_alt_orientations": 3}, "malformed_counts"),
    ({"normal_depth": True}, "malformed_counts"),
    ({"tumor_alt": 1}, "insufficient_tumor_alt"),
    ({"tumor_alt": 13}, "malformed_counts"),
    ({"population_af": 0.0009}, "population_af_below_threshold"),
    ({"population_af": float("nan")}, "malformed_population_af"),
    ({"population_af": True}, "malformed_population_af"),
])
def test_germline_screen(change, reason):
    evidence = dict(normal_depth=30, normal_ref=18, normal_alt=10,
                    normal_alt_orientations=2, tumor_depth=12, tumor_alt=2,
                    population_af=0.001)
    assert germline_evidence_reason(**(evidence | change)) == reason


def test_population_join_keeps_alt_specific_af_and_rejects_duplicates(tmp_path):
    from build_wes_germline_review import load_population

    calls = tmp_path / "source.vcf"
    calls.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr2,length=100>\n"
        "##INFO=<ID=GNOMAD_AF,Number=A,Type=Float,Description=\"Population AF\">\n"
        "##INFO=<ID=THREE_CLASS_BASELINE_FILTER,Number=1,Type=String,Description=\"Original class\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr2\t5\t.\tC\tA,T\t.\tPASS\tGNOMAD_AF=0.02,0.01;THREE_CLASS_BASELINE_FILTER=Somatic\n"
        "chr2\t5\t.\tC\tA\t.\tPASS\tGNOMAD_AF=0.03\n"
    )
    wanted = {("chr2", 5, "C", "T"), ("chr2", 5, "C", "A")}
    kept = load_population(calls, wanted)
    af, baseline, native = kept["chr2", 5, "C", "T"]
    assert af == pytest.approx(0.01)
    assert baseline == "Somatic" and native is None
    assert kept["chr2", 5, "C", "A"] == (None, None, None)


def test_bound_inputs_fail_closed_on_digest_mismatch(tmp_path):
    from build_wes_germline_review import bind

    path = tmp_path / "proof.json"
    path.write_text("{}")
    pins = {}
    with pytest.raises(ValueError, match="Receipt mismatch"):
        bind(path, "0" * 64, pins)
    assert not pins


def test_independent_indel_observer_requires_both_anchors():
    import pysam

    from audit_wes_germline_review import spanning_query

    read = pysam.AlignedSegment()
    read.reference_start = 0
    read.query_sequence = "A" * 22
    read.cigarstring = "10M2I10M"
    assert spanning_query(read, 8, 12) == list(range(8, 14))
    assert spanning_query(read, 8, 22) is None
    read.cigarstring = "10M2N12M"
    assert spanning_query(read, 8, 14) is None
