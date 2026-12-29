"""Behavior at the boundaries of the paired and RNA-assisted Seq2Neo manifests."""

import pytest

from scripts.seq2neo_v3 import select


@pytest.fixture
def somatic():
    return {
        "v2": "HOLD",
        "guard": ".",
        "label": "S",
        "kind": "SNV",
        "dna_primary": True,
        "caller": "PASS",
        "pass_count": 3,
        "old_multi": False,
        "dp": 25,
        "ad_sum": 25,
        "ad_alt": 5,
        "t_hq": 24,
        "t_templates": 25,
        "t_hq_alt": 5,
        "t_focal": 5,
        "t_unique_fragments": 4,
        "t_paired_orientation_min": 2,
        "t_mixed_alt": 0,
        "t_competing": 0,
        "t_clean_alt_templates": 0,
        "t_local_near3": 1,
        "t_local_near8": 1,
        "t_exact3": 5,
        "t_exact8": 5,
        "s8_plain": 5,
        "s8_spans": 4,
        "s8_both": 2,
        "n_templates": 50,
        "n_focal": 0,
        "n_hq": 45,
        "n_hq_alt": 0,
        "n_competing": 0,
        "n_mixed_alt": 0,
        "n_exact3": 0,
        "n_exact8": 0,
        "rna_templates": 15,
        "rna_focal": 5,
        "rna_mixed_alt": 0,
        "rna_hq": 12,
        "rna_hq_alt": 5,
        "r_exact8": 5,
    }


def test_shared_dna_can_survive_full_read_edits_without_expression(somatic):
    no_rna = {k: v for k, v in somatic.items() if not k.startswith(("r_", "rna_"))}
    call = select(no_rna)
    assert call.tier == "DNA_SOMATIC"
    assert call.reason(False) == call.reason(True) == "."
    assert select(somatic) == call
    assert select(dict(somatic, s8_spans=1)).tier == "HOLD"


@pytest.mark.parametrize(
    "change",
    [
        {"t_hq_alt": 1},
        {"t_unique_fragments": 1},
        {"t_hq": 9},
        {"n_hq": 19},
        {"n_hq_alt": 1},
        {"n_mixed_alt": 1},
        {"n_exact3": 1},
        {"n_exact8": None},
        {"n_focal": 2},
        {"old_multi": True},
        {"guard": "REPEAT_CAPTURE"},
        {"guard": "REPEAT_OVERLAP"},
        {"t_mixed_alt": 3},
        {"n_competing": 6},
        {"caller": "GERMLINE"},
        {"dp": None},
        {"ad_sum": 9},
        {"ad_alt": 1},
        {"t_exact8": None},
        {"t_exact3": 1},
        {"s8_plain": 4},
    ],
)
def test_strong_rna_cannot_bypass_a_veto(somatic, change):
    decision = select(somatic | change)
    assert decision.tier == "HOLD"
    assert decision.reason(False) == decision.reason(True) != "."


def test_two_template_support_must_span_both_orientations(somatic):
    weak = dict(
        somatic,
        pass_count=2,
        dp=12,
        ad_sum=11,
        ad_alt=2,
        t_hq_alt=2,
        t_focal=2,
        t_unique_fragments=2,
        t_local_near8=2,
        t_exact3=2,
        t_exact8=2,
        s8_plain=2,
        s8_spans=2,
        s8_both=1,
        t_paired_orientation_min=1,
    )
    assert select(weak).tier == "DNA_SOMATIC"
    for change in (
        {"n_competing": 1},
        {"t_competing": 1},
        {"s8_both": 0},
        {"s8_spans": 1},
    ):
        assert select(weak | change).tier == "HOLD"


def test_trace_exception_and_native_single_vote_are_separate(somatic):
    trace = dict(somatic, n_focal=1, t_clean_alt_templates=2)
    assert select(trace).tier == "DNA_SOMATIC"
    assert select(dict(trace, n_templates=49)).tier == "HOLD"
    assert select(dict(trace, t_hq=63)).tier == "HOLD"
    single = dict(somatic, pass_count=1, t_clean_alt_templates=2)
    assert select(single).tier == "DNA_SINGLE"
    for change in (
        {"n_focal": 1},
        {"s8_both": 0},
        {"t_hq_alt": 3},
        {"t_clean_alt_templates": 1},
        {"pass_count": 0},
    ):
        assert select(single | change).tier == "HOLD"
    assert (
        select(dict(single, caller="RefCall", dna_primary=False)).tier == "RNA_SOMATIC"
    )


def test_rna_selects_only_the_additional_experiment(somatic):
    rescue = dict(somatic, dna_primary=False, rna_hq_alt=2, r_exact8=2)
    picked = select(rescue)
    assert picked.tier == "RNA_SOMATIC"
    assert picked.reason(True) == "." and picked.reason(False) == "RNA_DEPENDENT"
    for change in ({"r_exact8": None}, {"rna_mixed_alt": 2}, {"rna_hq_alt": 1}):
        assert select(rescue | change).tier == "HOLD"
    one = dict(somatic, t_paired_orientation_min=0, t_local_near8=2, s8_both=0)
    assert select(one).tier == "RNA_SOMATIC"
    assert select(dict(one, rna_hq=100)).tier == "HOLD"


@pytest.fixture
def germline(somatic):
    return dict(
        somatic,
        label="G",
        caller="GERMLINE",
        pass_count=None,
        gq=30,
        n_hq=20,
        n_hq_alt=5,
        n_templates=25,
        n_focal=5,
        n_exact3=5,
        n_exact8=5,
        n_starts=3,
        n_clean_alt_templates=0,
        n_local_near3=3,
        n_local_near8=1,
    )


def test_germline_requires_matching_local_sequence_in_both_libraries(germline):
    assert select(germline).tier == "DNA_GERMLINE"
    for change in (
        {"n_exact3": 1},
        {"n_exact8": 3},
        {"n_focal": 3},
        {"gq": 29},
        {"n_hq": 11},
        {"t_exact3": None},
        {"n_hq_alt": 3},
        {"n_competing": 3},
    ):
        assert select(germline | change).tier == "HOLD"
    short = dict(germline, n_exact8=0, t_exact8=0, t_local_near3=3)
    assert select(short).tier == "DNA_GERMLINE"
    assert select(dict(short, kind="INDEL")).tier == "HOLD"
    assert select(dict(short, n_starts=2)).tier == "HOLD"


def test_weak_tumor_germline_needs_strong_normal_and_expression(germline):
    weak = dict(
        germline,
        t_hq_alt=2,
        t_exact3=2,
        t_exact8=2,
        t_local_near8=2,
        t_paired_orientation_min=0,
    )
    assert select(weak).tier == "RNA_GERMLINE"
    for change in (
        {"n_hq": 19},
        {"n_hq_alt": 4},
        {"r_exact8": 2},
        {"rna_hq": 51},
        {"t_hq_alt": 1},
    ):
        assert select(weak | change).tier == "HOLD"


def test_baseline_and_unknown_are_distinct(somatic):
    assert select(dict(somatic, v2="KEEP")).tier == "V2"
    with pytest.raises(ValueError, match="label"):
        select(dict(somatic, label="E"))
