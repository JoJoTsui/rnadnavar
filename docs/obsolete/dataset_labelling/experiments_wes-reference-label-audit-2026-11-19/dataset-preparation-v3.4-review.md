# Adversarial review of dataset-preparation v3.4

**Status:** review only. No execution is authorized by this document. v3.4's
G0–G3 release gates remain in force.

**Revision 2 note (2026-11-20):** v3.4 was revised after this review. Candidate
generation is now restricted to **1–3 trial samples** and is forbidden for the
58-sample pool; the full build is **input-stratified** with extrapolated
candidate coverage; a **G0.5 trial review** gate was added; and the training
arms are selected after the trial. R1 (58-sample candidate-generation scope) is
therefore resolved, and R2/R4/R7/R11 are narrowed to the trial/full-build
split. The remaining findings are R3, R5, R6 and R8–R13.

**Reviewed document:**
[`dataset-preparation-v3.4.md`](dataset-preparation-v3.4.md).

**Prior review:**
[`dataset-preparation-v3.2-review.md`](dataset-preparation-v3.2-review.md)
(revision 2).

**Scope of this review:** v3.4 already incorporates the v3.2 findings. This
review checks whether the new design introduces new risks, whether its
measurement definitions are sound, and what is genuinely still open.

---

## 0. Verdict

v3.4 is a comprehensive design. It closes the v3.2 gaps: candidate-matched
primary plus two ablations, explicit coordinate and label contracts,
gnomAD/normal/RNA/COSMIC policies, bidirectional coverage diagnostics, exposure
arithmetic, label-risk audit, consumer merge dry run, and staged release gates.

The remaining issues are not about label provenance. They are about **scope and
cost**, **whether the primary view will be viable**, **the development
population for the accuracy-promotion contract**, and **a few measurement
definitions that could make the ablations confounded**. None requires a
rewrite; each needs a decision or a precise definition before G0/G1.

---

## 1. What v3.4 fixed

| v3.2 finding | v3.4 response |
|---|---|
| F1 coverage unmeasured | P0.1 bidirectional candidate coverage; primary candidate-matched view; full 58-sample exact join |
| F2 exposure unanalyzed | P0.2 exposure and optimizer-schedule arithmetic; full-planner exposure after selection |
| F3 integration path missing | P0.4 consumer merge dry run; Stage D merge options; VCF-level default |
| F4 no confirmation set | SEQC2 + HG008 final; 5 reserved developmental; HG008 scope stated |
| F5 gnomAD/normal/RNA gaps | gnomAD 0.001; normal ALT>0 excludes; DP≥20 primary; detection limit; RNA ambiguity policy |
| S1 pilot only ALT | Full native×`precap` ALT/VAF/DP joint table |
| S2 caps not tied to exposure | Caps chosen after diagnostics; exposure arithmetic |
| S3 undefined fields | Coordinate contract, typed states, per-view dispositions |
| S4 wrong reason field | `THREE_CLASS_NATIVE_RATIONALE` with `decision:` token |
| S5 two checkouts | Pinned `99025ef`; consumer compatibility check |
| S6 RNA discarded | `precap_tr_*` + `REDI_CANONICAL`; RNA policy |
| S7 no per-sample yield rule | Yield-review triggers; no silent drops |
| S8 provenance lost | `WEAK_LABEL_SOURCE`; sidecar key list; INFO not weight |
| S9 no label_qc | Tier-A checks including R1 |
| S10 no cost estimate | Preflight cost fields and P0.2 budget |

This is a strong revision.

---

## 2. Remaining findings

### R1. Scope and cost expansion needs explicit confirmation (major)

v3.4 makes the **candidate-matched view primary** and requires **full 58-sample
production candidate generation**. It also defines **three selection views**
and **five training arms** (control, native-stratified, input-stratified,
candidate-matched, positive-preservation).

This is a large expansion from the earlier operator position ("candidate
generation omitted intentionally; a few samples is okay"). The design is
coherent, but the operator should confirm the scope and see the budget:

| Item | Estimate | Basis |
|---|---|---|
| 58-sample candidate generation | ~38–58 h serial; ~5–8 h at 8-way | audit §19.1, 39–60 min/sample |
| Candidate storage | ~19 M occurrences | SEQC2 stream is 325,495 for one sample |
| Precap evidence | ~40–75 h serial for ~2.3 M loci | audit §19.1 feature build scaled |
| Training arms | 5 arms × 3 seeds × 3–4 days ≈ 45–60 GPU-days | audit §30.2, ~73.5 h/retrain |
| Label-risk audit | manual stratified review; sample size TBD | P0.3 design |

**Decision:** keep v3.4-full, or adopt a lighter first trial (input-stratified
primary, candidate-matched as a 3-sample diagnostic/ablation, fewer arms). If
the full plan is intended, record the budget before G0/G1.

### R2. The candidate-matched primary has no viability threshold (major)

P0.1 reports candidate coverage but explicitly refuses the former 30 %/10 %
readings as universal gates. That is scientifically fair, but the primary view
still needs a **predeclared minimum absolute yield** — for example, selected
candidate-matched rows per sample and per stratum, and post-cap coverage of the
eligible candidate population.

Without it, a primary view with 50 rows/sample could still pass P0.1 and become
the merge default. The trial would then be labelled "candidate-matched" while
being too small to train.

**Decision:** define the primary-view viability rule in `diagnostic_policy.json`
before P0.1. It should combine absolute yield, post-cap coverage, and
error-stratified coverage, not a single fraction.

### R3. The 10-sample development population is undefined (major)

§11 cites the model repository contract: "at least 10 declared development
samples by three seeds". The five reserved samples do not satisfy it. The plan
says "any separately declared development population required by the model
repository's sample-count contract", but does not name it.

This matters because the accuracy-promotion claim needs a development set that
is neither the 58 training samples nor the final benchmark. Options:

- hold out 10 of the 58 (reduces training data and changes the control);
- use the 5 reserved + 5 more from the 58 (same problem);
- use an external cohort;
- renegotiate the contract for this experiment.

**Decision:** name the development population before G3, and apply it to both
control and treatment.

### R4. Independent view ranks confound the ablation (serious)

§7.4 ranks each view by:

```text
sha256(sample_id|CHROM|POS|REF|ALT|selection_view|dataset_v3_4_20261119)
```

Because `selection_view` is in the hash, the candidate-matched selected set is
**not a subset** of the input-stratified selected set, even when the strata and
caps are identical. The two arms then differ by candidate membership **and** by
a different random draw. §11 asks for "matched sample/stratum sizes" to isolate
the effect, but the rank mechanism works against that.

**Fix:** use a shared rank (no `selection_view` in the salt) for the primary and
input views, select the input view first, and derive the candidate-matched view
as the subset of input-selected rows that are candidate-matched, topped up from
the candidate-matched over-cap pool only if the cap requires it. If separate
ranks are kept, match selected sizes per sample/stratum and report the overlap.

The native-stratified view uses different strata, so it must have its own rank;
that is expected, but its ALT0/1 rows should not be counted as ALT2 coverage and
the arm comparison should be matched on ALT2 count.

### R5. Candidate-coverage denominator must be the eligible population (serious)

P0.1 defines candidate coverage as "eligible native candidates divided by all
production ALT2 candidates in the declared stratum". If the denominator includes
chr1/chr21/chr22, non-capture, non-SNV or otherwise ineligible candidates, the
coverage estimate is diluted by sites the supplement can never cover.

**Fix:** define the denominator as production ALT2 **SNV** candidates in
chr2–chr20 that overlap the capture BED and pass the pre-cap eligibility
contract. Report the broader denominator separately as a diagnostic.

### R6. Joint attrition after all vetoes is what determines yield (serious)

The primary view applies, in sequence: native eligibility, SNV, chr2–20,
capture BED, candidate membership, gnomAD ≤0.001, no COSMIC hotspot, normal
DP≥20 and ALT=0, no normal-VCF ALT, no RNA ALT>0, `precap` ALT2, and target VAF/DP.

Reporting each tier separately is necessary but not sufficient. The operator
needs the **joint** eligible count after all vetoes, per sample and stratum. The
native pool may be large, but the joint primary pool could be a small fraction.

**Fix:** add a funnel table with counts after each veto and the joint eligible
count at the end, per sample/project/stratum. This is the number that sets the
caps.

### R7. Frozen caps vs full-planner exposure is a chicken-and-egg (serious)

Caps are frozen before the full run (§7.4). The exact full-cohort exposure is
computed only after full selection (§8.2). If the full-planner exposure falls
outside the target, §7.4 forbids editing the caps; the only route is a new
dataset version.

That is logically consistent but expensive. The plan should define:

- the acceptance range for full-planner exposure;
- what happens if it is outside: stop, new dataset version, or accept with a
  declared limitation;
- whether the P0.2 pilot estimate is allowed to set a conservative cap range
  that anticipates cohort variation.

Without this, the operator may pay for the full build and then discover the
exposure is unusable.

### R8. Known-positive diagnostic is a SEQC2 estimate, not a train-pool estimate (minor)

The round-4 ALT2 TPs are from the SEQC2 benchmark (`WES_LL_T_1`), not from the
58 train-pool samples. The `known_TP_RefCall_miss_rate` diagnostic is therefore
a SEQC2 development estimate unless the 58-sample native pool is separately
joined to known positives.

**Fix:** state the sample and scope explicitly. If the SEQC2 native VCF exists,
the estimate is valid for SEQC2; otherwise it is a proxy and must be labelled as
such.

### R9. gnomAD state eligibility is not enumerated (minor)

§7.2 requires "gnomAD AF<=0.001 or a declared non-common observation state, with
no resource failure". The schema defines `observed_af`, `not_found`,
`resource_unavailable` and `ambiguous`, but the selection rule does not say
which states are eligible.

**Fix:** enumerate: `observed_af <= 0.001` and `not_found` are eligible;
`resource_unavailable` and `ambiguous` are excluded. Equality at 0.001 remains
eligible.

### R10. `context_qc_state` is in the schema but undefined (minor)

The selected-row schema includes `context_qc_state`, but §6.3 describes context
diagnostics without defining the field's values. Either define the controlled
vocabulary in `selection_policy.json` or remove the field from the required
schema.

### R11. Merge view choice is not specified (minor)

The primary merge uses the candidate-matched view, but if that view is small the
operator may prefer the larger input-stratified view. The plan says "The
selected view is merged" without a rule.

**Fix:** define the merge-view selection rule and record it in `handoff.json`
(`primary_training_view`, `merge_view`). A merge of a non-primary view must not
inherit `candidate_matched=true`.

### R12. Candidate-generator binding to inference time is implicit (minor)

§7.1 says "the actual config and code hash are authoritative", but it does not
require comparing the 58-sample candidate config to the round-4 inference-time
candidate manifest. The frozen policy is the product contract; the trial should
prove it used the same policy.

**Fix:** in preflight, compare the candidate generator config hash, code hash
and reference bindings to the round-4 candidate manifest, and record the
comparison in `provenance.json`.

### R13. P0.4 dry-run scope may miss cohort-level cache issues (minor)

The P0.4 dry run is on the diagnostic samples. That catches parser,
canonicalization and key-collision issues, but not cohort-level shard counts,
catalog identity or fingerprint behavior. Add a small multi-sample dry run
before G2, or state that the full-cohort dry run is part of G2.

### R14. Project representation is already satisfied (note, not a finding)

The 58-sample train pool has two projects: PRJNA298330 (7 samples) and
PRJNA298376 (51 samples). The three pilot samples cover both (3942 and 3812
from PRJNA298330; 4007 from PRJNA298376). The project-extension rule is
therefore a no-op for this cohort. Record that it was checked, rather than
assuming an extension sample will be added.

---

## 3. What is left to decide

### Before G0

1. **Scope:** v3.4-full (candidate-matched primary, 58-sample candidate
   generation, 5 arms) vs a lighter first trial (input-stratified primary,
   candidate-matched diagnostic, fewer arms). Confirm the budget.
2. **Primary-view viability rule:** minimum absolute yield and post-cap coverage.
3. **Rank design:** shared rank for primary/input views, or matched selected
   sizes per stratum.
4. **Coverage denominator:** eligible candidate population (chr2–20, capture,
   SNV).
5. **Joint attrition funnel:** counts after every veto, per sample/stratum.
6. **gnomAD/COSMIC/REDI resources:** exact paths, versions, fields, hotspot and
   canonical-editing definitions.
7. **Development population:** the 10-sample set for the accuracy-promotion
   contract (or a renegotiated contract).
8. **Diagnostic budgets:** P0.1 candidate generation, P0.2 simulation, P0.3
   reviewer time, P0.4 merge-dry-run environment.
9. **Known-positive diagnostic scope:** SEQC2-only estimate vs a train-pool
   proxy.

### Before G1

1. Exact caps per view/sample/stratum.
2. Whether any sensitivity view (normal DP<20, RNA-supported, gnomAD/COSMIC) is
   published, beyond the three released views.
3. Low-VAF sensitivity requirement and the positive-preservation arm.
4. Full 58-sample candidate-generation budget and storage.
5. Full-planner exposure acceptance range and the action if it is outside.
6. Any context mask justified by P0.3.

### Before G2

1. Merge point: VCF-level (default), cache-level or loader-level.
2. Merge view: primary candidate-matched vs input-stratified.
3. Merge compute/storage budget and anchor feature-parity procedure.
4. Cohort-level dry-run scope.

### Before G3

1. Development population, seeds, matched-step controls, calibration and exact
   ALT2 recall-preservation/safety margins.
2. Positive-preservation arm implementation, if required.
3. DNA-only vs DNA+RNA evaluation scope.
4. Training and benchmark budget.

---

## 4. Evidence checked

Read-only verification performed for this review.

| Claim | Source | Result |
|---|---|---|
| Train-pool project composition | `train_pool.review.json` | 58 samples: PRJNA298330 = 7, PRJNA298376 = 51; two projects |
| Pilot project coverage | sample IDs | 3942/3812 (PRJNA298330) + 4007 (PRJNA298376); both projects represented |
| Round-4 candidate stream | `wes-cont58-s152131-run-2026-11-18-r1/candidates/inhouse-dna/manifest.json` | SEQC2 sample (`WES_LL_T_1` / `WES_LL_N_1`), 325,495 candidates; **not** the 58-sample cohort |
| Candidate policy | same manifest | `tumor_supported`; SNV ALT≥2, VAF≥0, MQ≥10, BQ≥10, `max_normal_vaf=1.0`; matches audit §6 |
| Candidate DNA+RNA config | same manifest | separate config hash (`f2d38a…`); mode `dna_rna` |
| `precap` layout | `EvoSomatic_Continuous/evosomatic/phase1_v2.py` | `[3,4]`; `("tumor_dna","normal_dna","tumor_rna")` |
| Sampler | `staged_coverage_sampler_v2.py` | `CoverageRoundPlanner`; negatives by remaining natural ratio |
| Cache composition | `dataset_source_v1.py` | one source per sample; duplicate rejected |
| Derived-VCF overwrite | `cohort63_prepare_evosomatic_inputs.py` | opens target with `"w"`; asserts counts equal parquet |
| Model consumer commit | `/t9k/mnt/hdd/work/Vax/models/EvoSomatic` | `b6a0534…`; `parse_labeled_vcf` in `evosomatic/phase1_v2.py` |
| EvoSomatic evidence commit | `EvoSomatic_Continuous` | `99025ef…`; used read-only |
| Reference class size | `data/cohort63_20260921/provenance.json` | 11,629,779 Reference for 58 train samples |

---

## 5. Limits

- The cost estimates are from the audit's round-3/4 receipts and scale
  linearly; actual scheduler and storage costs may differ.
- The 3-sample coverage/exposure estimates are contrasts, not cohort estimates.
  The full 58-sample join is the authoritative measurement.
- I did not run candidate generation, `precap` extraction or training.
- The development-population requirement is taken from the plan's citation of
  the model-repo contract; the exact contract document was not re-read here.
