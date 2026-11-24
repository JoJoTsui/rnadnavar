from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_rna_conflict import summarize_observations


def test_mates_and_multiallelic_templates_are_aggregated_separately():
    rows = [
        {"template": ("rg1", "pair"), "allele": "ALT", "family": (1, 2)},
        {"template": ("rg1", "pair"), "allele": "REF", "family": (1, 2)},
        {"template": ("rg2", "pair"), "allele": "ALT", "family": (1, 2)},
        {"template": ("rg2", "pair"), "allele": "ALT", "family": None},
    ]
    assert summarize_observations(iter(rows)) == {
        "reads": {"REF": 1, "ALT": 3, "OTHER": 0, "MIXED": 0},
        "templates": {"REF": 0, "ALT": 1, "OTHER": 0, "MIXED": 1},
        "position_families": {"REF": 1, "ALT": 1, "OTHER": 0},
        "missing_family_reads": 1,
    }


def test_empty_counts_keep_complete_denominator_schema():
    result = summarize_observations([])
    assert set(result["templates"]) == {"REF", "ALT", "OTHER", "MIXED"}
    assert sum(result["reads"].values()) == sum(result["templates"].values()) == 0
    assert sum(result["position_families"].values()) == result["missing_family_reads"] == 0
