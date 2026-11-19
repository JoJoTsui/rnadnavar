# Adversarial review of dataset-preparation v3.2 — revision 2

**Status:** review only. No dataset build, feature rebuild, training, prediction
or benchmark evaluation is authorized by this document. The v3.2 release
condition remains in force.

**Reviewed document:**
[`dataset-preparation-v3.2.md`](dataset-preparation-v3.2.md).

**Revision 2 (2026-11-19):** records the operator decisions on F1–F5 and the
EvoSomatic checkout, adds the literature check for the gnomAD and
normal-evidence thresholds, and replaces the "fatal gaps" list with the much
shorter list of things that are actually still open.

---

## 0. Operator decisions recorded

| Item | Operator decision | Effect on this review |
|---|---|---|
| **F1 coverage** | Omitted intentionally; a few-sample test is acceptable | P0.1 is authorized on the three pilot samples. It is a diagnostic, not a hard gate. The only open question is the acceptance threshold. |
| **F2 exposure** | Same as F1; do the analysis on the same test samples | P0.2 is authorized on 3942/3812/4007. The only open question is the target share and whether to subsample the anchor Reference pool. |
| **F3 integration** | Build an **additional Reference-only** supplement; keep the existing three-class dataset **as-is**; merge both at the end; the output path is not important (alongside v1 is fine) | The "no integration path" objection is withdrawn. What remains is the **merge point**: VCF-level merge + feature rebuild, or cache-level concatenation. |
| **F4 confirmation** | Ignore the confirmation objection. SEQC2 and HG008 are the **final benchmark**; the 5 reserved samples are the **developmental** dataset | The objection is withdrawn. The only remaining caveat is HG008's scope (WGS, 5 eligible SNVs, no RNA), which the paper should state. |
| **F5 label safety** | Investigate and use literature to set thresholds | Literature check completed in §4. Recommendation: gnomAD 0.001 primary, normal ALT>0 excluded, normal DP≥30 "supportive", detection limit recorded. |
| **EvoSomatic** | Use `/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_Continuous` read-only | Pin commit `99025ef2dd279c007c91b21a9baebea3377d1f9e` for both `precap` and the feature build. The model repository is a consumer, not the evidence source. |

With these decisions, v3.2 is much closer to executable. The review no longer
has four "fatal" objections; it has **two diagnostics to run, one integration
choice, and a small set of label-safety thresholds to confirm**.

---

## 1. Verdict (revised)

v3.2 is a careful specification of **label provenance** and, after the operator
decisions, a workable dataset-preparation spec. The remaining risk is not that
the labels are dishonest; it is that the supplement may be **too small or too
poorly matched** to the inference regime to change the model, and that the
merge path may cost more than expected.

The two authorized diagnostics answer those questions cheaply:

- **P0.1** — do the selected alleles cover the inference ALT2 regime?
- **P0.2** — are they a material share of the training signal?

If both answers are acceptable, the rest is mechanical. If either is poor, the
operator can stop before paying for the full build.

---

## 2. First-principles frame

A training example is useful only if it is (a) correctly labelled, (b) drawn
from the regime where the model fails, (c) numerous enough to move the decision
boundary, and (d) measurable against the final benchmark.

| Condition | v3.2 treatment | Remaining work |
|---|---|---|
| **C1 Label correctness** | Native RefCall + GT/PL/GQ/DP + other-caller and normal vetoes | Add gnomAD 0.001; exclude any normal ALT>0; replace "normal verified" with a detection-limit tier; optionally flag COSMIC hotspots |
| **C2 Distribution coverage** | `precap` ALT=2 + VAF/DP bands | Run P0.1 on 3942/3812/4007; publish the joint cross-tab; set the acceptance threshold |
| **C3 Training exposure** | Caps 6k–12k / 4k–8k per sample | Run P0.2 on the same samples; set the target share; decide whether to subsample anchors |
| **C4 Measurement** | Control retrain + stratified reporting | SEQC2 + HG008 final; 5 reserved developmental; state HG008's scope |

---

## 3. What the plan gets right

- Evidence namespaces are explicit and non-substitutable.
- Native eligibility is based on caller evidence, not `N_SUPPORT_CALLERS`.
- The anti-join is allele-level, not position-level.
- Deterministic hash ranking; caps are maxima; shortfalls are reported.
- Split protection: chr1/21/22 untouched for the primary experiment.
- Atomic publication, hash binding, preflight/dry-run/pilot/full.
- Honest limitations and a strongest-opposite-view section.
- No ALT≥4 negatives, no RNA-as-Reference, no TFRecord labels.

The revision should preserve all of these.

---

## 4. Label safety: literature check and recommended thresholds (F5)

### 4.1 gnomAD

The literature does not give one universal cutoff; it gives a defensible range
and a clear warning that the cutoff is assay-specific.

| Source | Guidance | Implication for a Reference negative |
|---|---|---|
| GATK Mutect2 docs | Tumor-only `--max-population-af` default **0.01**; `--af-of-alleles-not-in-resource` **5e-8** (tumor-only) / **1e-6** (tumor-normal); older default 0.001 | gnomAD is a **prior**, not a hard filter; 0.01 is the loosest default and too permissive for a Reference label |
| JMD 2019, *Optimization of Population Frequency Cutoffs* (S1525-1578(19)30084-4) | 1–2 % cutoffs are too high; optimal ≈ **4e-4** for pan-cancer WES, ≈ **0.001** for a clinical capture assay; assay-specific | Supports **0.001** for WES; 0.0004 is a reasonable stricter sensitivity check |
| PCGR tumor-only | `--gnomad_popmax_af_tolerated` default **0.001** | Clinical tumor-only consensus |
| Mission Bio | gnomAD AF ≥ **0.1 %** = germline | 0.001 |
| FDA HIVE DRAGEN | gnomAD ≥ **0.003 %** | Very sensitive filter; not appropriate as a hard Reference veto |
| Best-practices review (PMC7586657) | MAF **> 0.0001** recommended for filtering; high-confidence somatic calls **MAF < 0.001**; >10× in tumor and normal | A 0.0001–0.001 range, with 0.001 as the "high-confidence" boundary |
| EGA small-intestine cohort | gnomAD AF **0.0001** to remove germline variation | The strict end of the range |

There is also a well-known caveat: gnomAD filtering can remove true somatic
variants at recurrent hotspots (PIK3CA H1047R, IDH1 R132H, ASXL1). That matters
more for positive filtering than for a Reference negative, but it means a
COSMIC-hotspot flag is worth adding.

**Recommendation:**

- **Primary veto: `GNOMAD_AF > 0.001`.** Use the same field and threshold as
  the release's Germline class (`annotation_germline_freq_threshold = 0.001`).
  This is the clinical tumor-only consensus and the high-confidence boundary in
  the best-practices review.
- **Sensitivity analysis: 0.0001–0.0004 (strict) and 0.01 (lenient).** Report how
  many candidates each removes. The best-practices review recommends >0.0001
  for filtering, and the JMD 2019 pan-cancer optimum is ~0.0004; 0.001 is the
  release-consistent middle ground.
- Record the gnomAD version and whether the field is global AF or popmax AF.
  The release uses `GNOMAD_AF`; stay consistent.
- **Optional COSMIC flag:** if `COSMIC_ID` is present and the site is a known
  hotspot, flag it `cosmic_hotspot` and exclude it from selection unless the
  operator explicitly wants to keep it. This mirrors `label_qc.py` R3
  (`R1 AND COSMIC hit`).

### 4.2 Normal evidence

The literature separates two questions that v3.2 conflates:

1. **How much normal depth is needed to call somatic variants?** Here the
   consensus is 20–40× normal, with 40–60× for reliable germline exclusion.
2. **How much normal depth is needed to claim a site is Reference?** This is a
   detection-limit question. At DP=10, ALT=0 only rules out a germline variant
   above ~26 % VAF at 95 % confidence; for a 1 % VAF claim you need ~299×.

| Source | Guidance |
|---|---|
| Illumina tumor/normal white paper | Normal 20× reduces sensitivity; 30–40× recommended; 40× minimum for ~80 % of somatic variants at VAF 30 % |
| University of Utah CBI | Normal coverage **≥60×** to remove germline variants and artifacts |
| DRAGEN somatic mode | Normal coverage at least **half of tumor** coverage |
| Cell Reports 2018 (WES heterogeneity) | **47 %** of putative somatic mutations with normal depth **≤10** were confirmed germline-like |
| Best-practices review (PMC7586657) | >10× in both tumor and normal for high-confidence calls |
| Repo `assess_negative_label_evidence.py` | `ceil(log1p(-conf)/log1p(-max_af))` = **299×** for 1 % AF at 95 % confidence |

**Recommendation:**

- **Any `precap_nd_alt > 0` → exclude from selection**, regardless of depth.
  Low depth with ALT>0 is weak evidence *against* Reference, not absence of
  evidence. This fixes the directional error in v3.2 §4.2.
- **`normal_supportive`: DP ≥ 30 and ALT = 0.** This is the literature's
  somatic-calling range, not a truth claim.
- **`normal_weak`: DP 20–29 and ALT = 0.**
- **`normal_uninformative`: DP < 20.**
- Do **not** call any tier "verified". Record
  `normal_detection_limit_af = 1 - 0.05**(1/DP)` per row, and report the
  distribution. At DP=30 the limit is ~9.5 %; at DP=60 it is ~4.9 %; at DP=299
  it is ~1 %.
- **Sensitivity analysis:** DP ≥ 20 vs ≥ 30 vs ≥ 40; gnomAD 0.0001 vs 0.0004 vs
  0.001 vs 0.01.
- The gnomAD veto is the orthogonal check that compensates for low normal
  depth. Do not rely on normal ALT=0 alone.

### 4.3 Recommended eligibility delta

Add to v3.2 §3.2:

1. `GNOMAD_AF > 0.001` → exclude from selection as `gnomad_common`; keep the
   row in the superset with the flag.
2. `precap_nd_alt > 0` → exclude as `normal_alt_observed`.
3. Replace `normal_verified` with `normal_supportive` / `normal_weak` /
   `normal_uninformative`; record `normal_detection_limit_af`.
4. Optional: `COSMIC_ID` hotspot → flag `cosmic_hotspot`; exclude from
   selection unless the operator says otherwise.
5. Record the gnomAD version/field and the normal thresholds in
   `selection_policy.json`.

### 4.4 RefCall false negatives

The audit's §54.3 warns that expanding RefCall increases reliance on
DeepSomatic's false-negative behavior. Measure it once, as development
evidence: among the round-4 ALT2 TPs (47), how many are native RefCall? If a
material fraction are, the label policy suppresses true positives. This is a
diagnostic, not a veto.

---

## 5. Coverage and exposure: the two authorized diagnostics

### 5.1 P0.1 — candidate-universe coverage

Run the in-house candidate generator on `PRJNA298330_3942`,
`PRJNA298330_3812`, `PRJNA298376_4007` (the same three samples the plan uses
for the pilot), using the DNA+RNA candidate stream that matches the final
recipe. Compute `precap` at the candidate sites.

Report:

- the fraction of candidate ALT2 sites that are native-RefCall-eligible;
- the joint distribution of candidate ALT/VAF/DP × `precap` ALT/VAF/DP;
- the fraction of the round-4 ALT2 FP sites that would be eligible, if those
  sites belong to a sample with a native VCF; otherwise use the candidate
  stream as the proxy and say so;
- the number of candidate sites that are **not** in the native pool, by ALT and
  VAF band.

**Proposed acceptance rule** (choose before running):

| Eligible share of candidate ALT2 regime | Action |
|---:|---|
| ≥ 30 % | Proceed; the native pool is a reasonable proxy |
| 10–30 % | Proceed only with a declared coverage limitation, or add a candidate-matched arm |
| < 10 % | Stop; the supplement cannot cover the FP regime |

The operator may prefer this as advisory rather than a hard gate. Even
advisory, it sets the caps and the claim.

### 5.2 P0.2 — exposure arithmetic

On the same three samples, with the exact recipe/config/commit pinned:

- compute the supplement's share of Reference visits under
  `CoverageRoundPlanner` (natural-ratio allocation) and the hard-mining phase;
- report the share at the cap floor and cap ceiling;
- report the per-sample contribution (3942/3812 vs 4007).

The first-order arithmetic from the approved release:

| Supplement | Share of 11,629,779 Reference rows |
|---:|---:|
| 145 k | 1.2 % |
| 300 k | 2.5 % |
| 580 k | 4.8 % |
| 1.16 M | 9.1 % |
| 2.9 M | 20 % |

**Proposed target:** ≥10 % of Reference visits. If the native pool cannot reach
it, the options are:

1. accept a small-effect design and size the evaluation accordingly;
2. subsample the anchor Reference pool **for both control and treatment** so
   the supplement's share rises (a matched-prior design);
3. add a candidate-matched or synthetic-positive arm (out of current scope).

Option 2 changes the experiment from "add negatives" to "rebalance the
Reference class"; it must be pre-declared and applied to both arms. Do not
subsample only the treatment arm, or the comparison confounds class size with
the supplement.

---

## 6. Integration: supplement-only, merge later

The operator decision removes the "rebuild the three-class dataset" objection.
The remaining question is **where the merge happens**. There are three options:

| Option | How | Cost | Risk |
|---|---|---|---|
| **VCF-level** | Merge anchor review VCF + supplement VCF into a new versioned root; build features for the union | Full feature rebuild (~6.6 h/sample × 58 ≈ 380 sample-hours, ~2 days at 8-way parallelism) | Simplest; no model-repo change; most expensive |
| **Cache-level** | Build a supplement-only cache; concatenate its shards with the anchor cache and reindex | Cheaper feature build; needs a merge tool | New tool; must preserve shard/catalog identity; validation burden |
| **Loader-level** | Teach `PackedDataset` to read two sources per sample | No feature rebuild | Model-repo code change; identity/fingerprint rules |

**Recommendation:** VCF-level merge for the first execution. It is the least
error-prone and needs no model-repo change. The cost is real but bounded
(~2 days at 8-way parallelism). Cache-level is the optimization to do after
the first dataset proves useful.

Two traps remain regardless of the choice:

1. `scripts/cohort63_prepare_evosomatic_inputs.py` derives VCFs from the
   parquet and opens the target with mode `"w"` (overwrite). Re-running it
   against a merged root silently drops the supplement. Use a **new versioned
   root** and never point the anchor-preparation script at it.
2. The anchor derived VCFs must be byte-identical to the parquet-derived
   anchors before merging. Verify the hash; do not assume.

The output path itself is not a decision. `output_dataset_v3_2_20261119/`
alongside v1 is fine; what matters is that the merged root is new, hash-bound
and never overwritten.

---

## 7. Benchmark and confirmation (recorded)

The operator has decided: **SEQC2 and HG008 are the final benchmark**; the
**5 reserved samples are developmental**. The confirmation objection is
withdrawn.

One scope caveat remains, as a fact for the paper: HG008 is WGS, an 8-bin
engineering panel, 5 eligible SNVs, 0 eligible indels, and no RNA (audit §42).
It can test WGS generalization and truth-adapter compatibility; it cannot test
WES-specific or RNA-specific claims. State that scope rather than implying
HG008 is a WES benchmark.

---

## 8. Revised plan: v3.3 outline

### 8.1 Phase 0 — diagnostics (authorized)

- **P0.1** candidate-universe coverage on 3942/3812/4007.
- **P0.2** exposure arithmetic on the same samples.
- **P0.3** label-risk diagnostic: gnomAD distribution, normal ALT>0 rate at
  DP≥30/20–29/<20, RNA-editing overlap, RefCall false-negative estimate on the
  round-4 ALT2 TPs.
- **P0.4** merge-point choice (VCF-level recommended) and cost.

### 8.2 Phase 1 — Artifact A, revised eligibility

Add to v3.2 §3.2:

1. gnomAD `> 0.001` veto (sensitivity at 0.0004/0.01).
2. Any `precap_nd_alt > 0` → exclude.
3. Normal tiers `supportive` (DP≥30), `weak` (20–29), `uninformative` (<20);
   record `normal_detection_limit_af`; no "verified".
4. Optional COSMIC hotspot flag.
5. RNA fields from `precap` row 2 (`precap_tr_alt/dp/vaf`) and
   `REDI_CANONICAL`; no RNA veto.
6. Native fields `native_alt`, `native_dp`, `native_sum_ad`, `native_vaf`.
7. `other_caller_state`: `absent` / `present_no_ad` / `not_exported`.
8. `callable` → `capture_bed_overlap`, or implement the depth/MAPQ mask.
9. Deterministic ALT3 include/exclude.
10. Reason source: final `three_class.consensus.vcf.gz`, field
    `THREE_CLASS_NATIVE_RATIONALE`, token `decision:<reason>`.
11. `training_eligible`, `label_status`, and enumerated `selection_status`.
12. Pin EvoSomatic `99025ef` for `precap` and features; record it in
    `provenance.json`. Verify that the model repository's cache reader accepts
    the cache schema produced by that commit before the full build.

### 8.3 Phase 2 — Artifact B, revised selection

- Publish the full joint cross-tab, not marginals.
- Define bands on `precap` ALT/VAF/DP; validate them in the three-sample pilot.
- Set caps from the P0.2 exposure target.
- Add a per-sample yield floor and a sample-balanced sensitivity analysis.
- Report the substitution spectrum against the benchmark FP spectrum.
- Keep the hash rank, over-cap disposition and no-backfill rules.

### 8.4 Phase 3 — merge

- New versioned root; anchor VCFs byte-identical to the parquet derivation.
- VCF-level merge (recommended) or cache-level concatenation.
- Add `WEAK_LABEL_SOURCE` INFO to the merged rows; ship the supplement key
  list in the handoff.
- `label_qc.py` check (R1 at minimum) or a documented exemption.

### 8.5 Phase 4 — training and evaluation (held)

- Control retrain with the exact recipe/config/commit/seeds; define the
  run-to-run variance threshold.
- Treatment retrain; report the achieved exposure share.
- Primary: ALT2 TP/FP. Secondary: ALT≥4. Safety: Germline FP and retention on
  the existing Reference manifold. Calibration: reliability/Brier.
- Benchmark: SEQC2 + HG008; 5 reserved developmental; state HG008 scope.

---

## 9. What is left for the operator to decide

1. **Coverage acceptance threshold (P0.1).** Proposed: proceed at ≥30 %,
   review at 10–30 %, stop below 10 %. Is this advisory or a hard gate?
2. **Exposure target (P0.2).** Proposed: ≥10 % of Reference visits. If not
   reachable, choose between (a) a small-effect design, (b) a matched-prior
   design that subsamples anchors for **both** arms, or (c) a new positive arm.
3. **Merge point.** VCF-level full rebuild (recommended, ~380 sample-hours) vs
   cache-level concatenation (cheaper, new tool) vs loader-level multi-source
   (model change).
4. **First-release scope.** Proposed: SNVs only, native ALT2 only, ALT3
   disabled, indels excluded. Confirm, or enable ALT3/indels with their own
   pilot semantics.
5. **gnomAD and normal thresholds.** Confirm gnomAD `GNOMAD_AF > 0.001`
   primary, sensitivity at 0.0001/0.0004/0.01; normal `supportive` DP≥30, `weak`
   20–29, `uninformative` <20. Confirm the gnomAD version/field.
6. **COSMIC hotspot veto.** Exclude COSMIC hotspots from Reference selection,
   or only flag them?
7. **RNA evidence.** Record `precap_tr_*` and `REDI_CANONICAL`? Proposed: yes;
   nearly free and needed for RNA-stratified reporting. No RNA veto.
8. **Per-sample yield floor.** Proposed: report every sample; flag samples
   below 500 selected rows; do not drop them silently.
9. **HG008 scope.** Accept the WGS / 5-SNV / no-RNA limitation and state it, or
   invest in a WES truth set. No further confirmation objection.
10. **Budget approval.** Approve P0.1–P0.3 (three samples, roughly 3 h of
    candidate generation + ~3–6 h of `precap`) before the full build; approve
    the Phase 3 merge cost separately.

---

## 10. Evidence checked

Read-only verification performed for this review. Paths are relative to the
model repository `/t9k/mnt/hdd/work/Vax/models/EvoSomatic` unless absolute or
marked otherwise.

| Claim | Source | Result |
|---|---|---|
| 58 train-pool samples | `cohort63_model_review_20260921/train_pool.review.json` | 58 samples; reserved 5 |
| Reference class size | `data/cohort63_20260921/provenance.json` | 11,629,779 Reference for 58 train samples; median 126,595/sample |
| Parquet contents | `handoff_review_20260921/cohort63.review.parquet` | 14,342,597 rows; only Reference/Germline/Somatic; `GNOMAD_AF` populated for 6.1 M; `NEGATIVE_EVIDENCE_STATUS` all null |
| `precap` layout | `EvoSomatic_Continuous/evosomatic/phase1_v2.py` | `[3,4]`; modalities `("tumor_dna","normal_dna","tumor_rna")`; counts after QC, before 100-read cap |
| Split policy | `EvoSomatic_Continuous/evosomatic/phase1_v2.py` | `chr1_test_chr21_chr22_valid` |
| Sampler | `EvoSomatic_Continuous/evosomatic/staged_coverage_sampler_v2.py`, `train_pipeline_v3.py` | `CoverageRoundPlanner`; negatives allocated by remaining natural ratio; batch counts `(10,6,1)` in the final config |
| Cache composition | `EvoSomatic_Continuous/evosomatic/dataset_source_v1.py`, `cohort_manifest_v1.py` | one source per sample; duplicate sample rejected |
| Derived-VCF preparation | `scripts/cohort63_prepare_evosomatic_inputs.py` | derives from parquet, asserts counts equal parquet, opens target with `"w"` (overwrite) |
| Native reason location | `three_class.consensus.vcf.gz` (3942) | `THREE_CLASS_NATIVE_RATIONALE=...|decision:conflicting_native_reference_alt|class:NoConsensus`; absent from `native.vcf.gz` |
| `three_class_policy` order | `bin/vcf_utils/three_class_policy.py` | GQ<30 → confidence; DP<20 → depth; PL inconsistent → likelihoods; Germline ALT<3; Reference ALT>2 or VAF>5 % → conflicting reference alt |
| Other-caller fields | `native.vcf.gz` (3942) | `CALLERS=deepsomatic|mutect2|strelka` but `AD_BY_CALLER` can contain deepsomatic only |
| Negative-evidence detection limit | `bin/assess_negative_label_evidence.py` | 299× at 1 %/95 % |
| gnomAD threshold | `bin/vcf_utils/classification_config.py`, `bin/label_qc_config.json` | 0.001 (germline), `af_common=0.001`, `af_strong=0.01` |
| EvoSomatic checkout | `EvoSomatic_Continuous` | commit `99025ef2dd279c007c91b21a9baebea3377d1f9e`; used read-only per operator |
| gnomAD literature | GATK Mutect2 docs; JMD 2019 S1525-1578(19)30084-4; PCGR; Mission Bio; FDA HIVE DRAGEN; PMC7586657 | Range 0.0001–0.01; clinical consensus 0.001; 4e-4 for pan-cancer WES |
| Normal-depth literature | Illumina tumor/normal white paper; Utah CBI; DRAGEN somatic mode; Cell Reports 2018; PMC7586657 | 20–40× for somatic calling; 40–60× for germline exclusion; normal ≤10 is unsafe |

---

## 11. Limits of this review

- The exposure figures are first-order: they assume the coverage planner's
  natural-ratio allocation and do not simulate the hard-mining phase. P0.2
  must compute the real share under the frozen recipe.
- The pilot rates are from three samples and SNVs only; the cohort yield is an
  extrapolation, not a measurement.
- I did not run the candidate generator, the `precap` extraction or any
  training.
- The gnomAD and normal thresholds are recommendations from the literature and
  the repository's own policy, not a fitted result. The sensitivity analysis
  in §4 is the right way to choose among them.
