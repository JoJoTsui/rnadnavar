from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples/seq2neo/scripts"))
from audit_wes_distinct_template import benchmark_eligible, cohort_eligible


def test_benchmark_preserves_absent_mate_opportunity_as_an_observation():
    row = {
        "baseline_pass": True,
        "corrected_alt2": True,
        "in_scope": True,
        "normal": {"usable_templates": 20, "alt_templates": 0},
        "tumor": {"alt_templates": 2, "discordant_alt_mate_templates": 0,
                  "dual_mate_alt_templates": 0},
    }
    assert benchmark_eligible(row)
    assert not benchmark_eligible(dict(row, normal=None))
    row["tumor"]["discordant_alt_mate_templates"] = 1
    assert not benchmark_eligible(row)


def test_cohort_excludes_mixed_alt_and_unmeasured_normal():
    tumor = {"corrected_depth": 39, "corrected_alt": 2,
             "alt_bearing": 2, "mixed_ref_alt": 0, "templates": {"ALT": 2}}
    normal = {"corrected_depth": 20, "corrected_alt": 0, "alt_bearing": 0}
    assert cohort_eligible({"tumor_dna": tumor, "normal_dna": normal})
    assert not cohort_eligible({"tumor_dna": tumor,
                                "normal_dna": dict(normal, corrected_depth=None)})
    assert not cohort_eligible({"tumor_dna": tumor,
                                "normal_dna": dict(normal, alt_bearing=1)})
    assert not cohort_eligible({"tumor_dna": dict(tumor, alt_bearing=3),
                                "normal_dna": normal})
