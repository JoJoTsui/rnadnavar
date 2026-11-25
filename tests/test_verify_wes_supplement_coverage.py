#!/usr/bin/env python3
"""Behavioral tests for verify_wes_supplement_coverage.py.

Every test drives the CLI as an external process and asserts on observable
behavior only: exit code, stderr message, and the JSON report.
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "bin", "verify_wes_supplement_coverage.py")

KINDS = ("SNV", "insertion", "deletion")

# sample -> group.  Three groups so the default group floor (3) can be met.
FIT = {
    "S1": "G1",
    "S3": "G2",
    "S5": "G3",
}
GROUP_SAMPLE = {"G1": "S1", "G2": "S3", "G3": "S5"}

BASES = {
    "SNV": ("A", "G"),
    "insertion": ("A", "AGGT"),
    "deletion": ("AGGT", "A"),
}


def row(
    kind="SNV",
    pos=100,
    chrom="chr5",
    sample="S1",
    cell="c1",
    target="Reference",
    tier="supervised",
    evidence="verified",
    feature_verified=True,
    novelty_verified=True,
    haplotype_verified=True,
):
    ref, alt = BASES[kind]
    return {
        "sample": sample,
        "key": [chrom, pos, ref, alt],
        "kind": kind,
        "cell": cell,
        "target": target,
        "tier": tier,
        "evidence": evidence,
        "feature_verified": feature_verified,
        "novelty_verified": novelty_verified,
        "haplotype_verified": haplotype_verified,
    }


def qualified_rows(kind="SNV", per_group=7, groups=("G1", "G2", "G3"), cell="c1", **kwargs):
    """Rows for one cell: `per_group` rows in each of `groups`."""
    out = []
    position = 1000
    for group in groups:
        for _ in range(per_group):
            position += 1
            out.append(row(kind=kind, pos=position, sample=GROUP_SAMPLE[group], cell=cell, **kwargs))
    return out


def benchmark(
    cells=None,
    arms=("DNA", "DNA+RNA"),
    kinds=KINDS,
    fit=None,
):
    if cells is None:
        cells = {"c1": 100, "unassessable": 5}
    return {
        "modes": {
            arm: {kind: dict(cells) for kind in kinds}
            for arm in arms
        },
        "fp_totals": {arm: {kind: sum(cells.values()) for kind in kinds} for arm in arms},
        "canonical_fit": dict(FIT if fit is None else fit),
    }


class VerifierCliTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmpdir = self._tmp.name
        self.bench_path = os.path.join(self.tmpdir, "benchmark.json")
        self.elig_path = os.path.join(self.tmpdir, "eligible.jsonl")
        self.out_path = os.path.join(self.tmpdir, "report.json")

    def tearDown(self):
        self._tmp.cleanup()

    # -- helpers ----------------------------------------------------------

    def write_inputs(self, bench, rows):
        with open(self.bench_path, "w", encoding="utf-8") as handle:
            json.dump(bench, handle)
        with open(self.elig_path, "w", encoding="utf-8") as handle:
            for item in rows:
                handle.write(json.dumps(item) + "\n")

    def run_cli(self, bench=None, rows=None, extra_args=()):
        if bench is not None:
            self.write_inputs(bench, rows or [])
        proc = subprocess.run(
            [sys.executable, SCRIPT, self.bench_path, self.elig_path, self.out_path]
            + list(extra_args),
            capture_output=True,
            text=True,
        )
        report = None
        if os.path.exists(self.out_path):
            with open(self.out_path, encoding="utf-8") as handle:
                report = json.load(handle)
        return proc, report

    def full_pass_rows(self):
        rows = []
        for kind in KINDS:
            rows.extend(qualified_rows(kind=kind))
        return rows

    # -- tests ------------------------------------------------------------

    def test_full_pass_reports_pass(self):
        proc, report = self.run_cli(benchmark(), self.full_pass_rows())
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIsNotNone(report)
        self.assertEqual(report["result"], "pass")
        self.assertEqual(report["missing"], [])
        self.assertEqual(report["rows"]["admitted"], 21 * 3)
        self.assertEqual(report["rows"]["rejected"], 0)
        # analysis-only labelling and input digests
        self.assertTrue(report["analysis_only"])
        self.assertIn("ANALYSIS ONLY", report["label"])
        self.assertEqual(len(report["inputs"]["benchmark_json"]["sha256"]), 64)
        self.assertEqual(len(report["inputs"]["eligible_jsonl"]["sha256"]), 64)
        self.assertFalse(report["config"]["thresholds_depend_on_normal_depth"])
        # unassessable cell stays in the denominator, never covered
        arm = report["arms"]["DNA"]
        snv = arm["kinds"]["SNV"]
        self.assertEqual(snv["fp_denominator"], 105)
        self.assertEqual(snv["fp_numerator"], 100)
        self.assertAlmostEqual(snv["fp_fraction"], 100 / 105)
        self.assertFalse(snv["cells"]["unassessable"]["covered"])
        self.assertTrue(snv["cells"]["c1"]["covered"])
        self.assertEqual(snv["cells"]["c1"]["qualified_variants"], 21)
        self.assertEqual(snv["cells"]["c1"]["groups"], 3)
        self.assertTrue(arm["checks"]["overall_fraction"])
        self.assertTrue(arm["checks"]["snv_fraction"])
        self.assertTrue(arm["checks"]["indel_fraction"])
        self.assertTrue(arm["checks"]["covered_insertion_cell"])
        self.assertTrue(arm["checks"]["covered_deletion_cell"])

    def test_weak_rows_never_count(self):
        rows = []
        for kind in KINDS:
            rows.extend(qualified_rows(kind=kind, tier="weak"))
        proc, report = self.run_cli(benchmark(), rows)
        self.assertEqual(proc.returncode, 1)
        self.assertEqual(report["result"], "fail")
        self.assertEqual(report["rows"]["admitted"], 0)
        self.assertEqual(report["rows"]["excluded_by_reason"]["weak_tier"], 21 * 3)
        self.assertEqual(report["arms"]["DNA"]["kinds"]["SNV"]["fp_numerator"], 0)

    def test_masked_rows_never_count_and_require_null_target(self):
        rows = []
        for kind in KINDS:
            rows.extend(qualified_rows(kind=kind, tier="masked", target=None))
        bad_masked = row(kind="SNV", pos=9000, tier="masked", target="Reference")
        proc, report = self.run_cli(benchmark(), rows + [bad_masked])
        self.assertEqual(proc.returncode, 1)
        self.assertEqual(report["result"], "fail")
        self.assertEqual(report["rows"]["admitted"], 0)
        self.assertEqual(report["rows"]["excluded_by_reason"]["masked_tier"], 21 * 3)
        self.assertEqual(report["rows"]["excluded_by_reason"]["masked_row_target_not_null"], 1)
        self.assertEqual(report["rows"]["rejected"], 1)

    def test_donor_floor_requires_min_rows_and_min_groups(self):
        # enough rows, too few groups
        rows = qualified_rows(kind="SNV", per_group=11, groups=("G1", "G2"))
        proc, report = self.run_cli(benchmark(), rows)
        self.assertEqual(proc.returncode, 1)
        cell = report["arms"]["DNA"]["kinds"]["SNV"]["cells"]["c1"]
        self.assertEqual(cell["qualified_variants"], 22)
        self.assertEqual(cell["groups"], 2)
        self.assertTrue(cell["meets_variant_floor"])
        self.assertFalse(cell["meets_group_floor"])
        self.assertFalse(cell["covered"])

        # enough groups, too few rows
        rows = qualified_rows(kind="SNV", per_group=6, groups=("G1", "G2", "G3"))
        proc, report = self.run_cli(benchmark(), rows)
        self.assertEqual(proc.returncode, 1)
        cell = report["arms"]["DNA"]["kinds"]["SNV"]["cells"]["c1"]
        self.assertEqual(cell["qualified_variants"], 18)
        self.assertEqual(cell["groups"], 3)
        self.assertFalse(cell["meets_variant_floor"])
        self.assertFalse(cell["covered"])

    def test_missing_indel_denominator_gives_null_result(self):
        bench = benchmark(kinds=("SNV", "insertion"))
        proc, report = self.run_cli(bench, self.full_pass_rows())
        self.assertEqual(proc.returncode, 3)
        self.assertIsNone(report["result"])
        self.assertIn("modes.DNA.deletion", report["missing"])
        self.assertIn("modes.DNA+RNA.deletion", report["missing"])

    def test_indel_requires_haplotype_verified(self):
        rows = []
        for kind in KINDS:
            haplotype = kind != "insertion"
            rows.extend(qualified_rows(kind=kind, haplotype_verified=haplotype))
        proc, report = self.run_cli(benchmark(), rows)
        self.assertEqual(proc.returncode, 1)
        self.assertEqual(report["result"], "fail")
        self.assertEqual(report["rows"]["excluded_by_reason"]["haplotype_not_verified"], 21)
        insertion = report["arms"]["DNA"]["kinds"]["insertion"]
        self.assertEqual(insertion["fp_numerator"], 0)
        self.assertFalse(insertion["cells"]["c1"]["covered"])
        self.assertTrue(report["arms"]["DNA"]["kinds"]["deletion"]["cells"]["c1"]["covered"])

    def test_duplicate_admitted_group_key_fails_input(self):
        rows = qualified_rows(kind="SNV")
        duplicate = row(kind="SNV", pos=1001, sample="S1")
        proc, report = self.run_cli(benchmark(), rows + [duplicate])
        self.assertEqual(proc.returncode, 2)
        self.assertIn("duplicate", proc.stderr.lower())
        self.assertIsNone(report)
        self.assertFalse(os.path.exists(self.out_path))

    def test_holdout_chromosomes_are_excluded_and_fail_coverage(self):
        rows = []
        for kind in KINDS:
            rows.extend(qualified_rows(kind=kind, chrom="chr22"))
        proc, report = self.run_cli(benchmark(), rows)
        self.assertEqual(proc.returncode, 1)
        self.assertEqual(report["result"], "fail")
        self.assertEqual(report["holdout"]["excluded_rows"], 21 * 3)
        self.assertEqual(report["rows"]["admitted"], 0)
        self.assertEqual(report["rows"]["excluded_by_reason"]["holdout_chromosome"], 21 * 3)
        self.assertEqual(report["arms"]["DNA"]["kinds"]["SNV"]["fp_numerator"], 0)

    def test_sample_outside_canonical_fit_is_rejected(self):
        rows = qualified_rows(kind="SNV")
        rows.append(row(kind="SNV", pos=9000, sample="S9"))
        proc, report = self.run_cli(benchmark(), rows)
        self.assertEqual(proc.returncode, 1)
        self.assertEqual(report["rows"]["excluded_by_reason"]["sample_not_in_canonical_fit"], 1)

    def test_linked_aliases_cannot_both_be_canonical(self):
        proc, report = self.run_cli(benchmark(fit={**FIT, "S2": "G1"}), [])
        self.assertEqual(proc.returncode, 2)
        self.assertIn("one sample per linked group", proc.stderr)
        self.assertIsNone(report)

    def test_missing_fp_mass_fails_input(self):
        profile = benchmark()
        del profile["modes"]["DNA"]["SNV"]["unassessable"]
        proc, report = self.run_cli(profile, self.full_pass_rows())
        self.assertEqual(proc.returncode, 2)
        self.assertIn("FP mass mismatch", proc.stderr)
        self.assertIsNone(report)

    def test_admitted_cell_outside_profile_is_reported(self):
        extra = row(cell="rare_valid_cell", pos=9000)
        proc, report = self.run_cli(benchmark(), self.full_pass_rows() + [extra])
        self.assertEqual(proc.returncode, 0)
        self.assertEqual(report["qualified_out_of_profile"], [
            {"kind": "SNV", "cell": "rare_valid_cell", "rows": 1, "groups": 1}
        ])

    def test_measured_zero_indel_mass_has_no_fraction_and_still_requires_examples(self):
        profile = benchmark()
        for arm in profile["modes"]:
            profile["modes"][arm]["insertion"] = {}
            profile["fp_totals"][arm]["insertion"] = 0
        proc, report = self.run_cli(profile, self.full_pass_rows())
        self.assertEqual(proc.returncode, 0, proc.stderr)
        ins = report["arms"]["DNA"]["kinds"]["insertion"]
        self.assertEqual(ins["fp_denominator"], 0)
        self.assertIsNone(ins["fp_fraction"])
        rows = [row for row in self.full_pass_rows() if row["kind"] != "insertion"]
        proc, report = self.run_cli(profile, rows)
        self.assertEqual(proc.returncode, 1, proc.stderr)
        self.assertFalse(report["arms"]["DNA"]["checks"]["covered_insertion_cell"])

    def test_complex_length_change_does_not_count_as_deletion(self):
        complex_row = row(kind="deletion", pos=9000)
        complex_row["key"][2:] = ["AAC", "GT"]
        proc, report = self.run_cli(benchmark(), self.full_pass_rows() + [complex_row])
        self.assertEqual(proc.returncode, 1, proc.stderr)
        self.assertEqual(report["rows"]["excluded_by_reason"]["complex_length_change"], 1)

    def test_report_is_written_atomically_as_valid_json(self):
        proc, report = self.run_cli(benchmark(), self.full_pass_rows())
        self.assertEqual(proc.returncode, 0)
        self.assertTrue(os.path.isfile(self.out_path))
        leftovers = [n for n in os.listdir(self.tmpdir) if n.startswith(".tmp-")]
        self.assertEqual(leftovers, [])
        self.assertIsInstance(report, dict)
        self.assertIn("DNA", report["arms"])
        self.assertIn("DNA+RNA", report["arms"])


if __name__ == "__main__":
    unittest.main()
