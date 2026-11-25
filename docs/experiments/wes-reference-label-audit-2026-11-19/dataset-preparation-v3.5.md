# Dataset preparation v3.5

Use the [supplement preparation rules](v3.5-supplement-preparation-rules.md) for the current cohort acquisition, admission, and evaluation workflow. This document retains the original design and pilot history.

**Status: Design revision 2 (2026-11-21). Pilot tooling integrated. Study execution held.**

**Current checkpoint.** The split-aware screen excludes both training aliases of reserved patient 3812. Adding `PRJNA298330_3978` brings the measured yield to 89,091 primary rows across five eligible aliases. Under the proposed 20k / 10k ceilings, the two highest-yield aliases supply 93.3% of measured capped rows. Two cross-accession ALT2 leads fell below the primary VAF band. The sixth screen admitted zero labels. G1 and training remain held pending admission and runtime evidence. SEQC2 model and read-evidence diagnostics inform the benchmark hypotheses. [Sixth-sample results](/t9k/mnt/.codex/artifacts/wes-alt2/v35-sixth-screen-VBhfa6GA/sixth-screen-results.md) · [Earlier split-aware projection](/t9k/mnt/.codex/artifacts/wes-alt2/v35-split-balance-8gi829tS/projection.json).

**Template-evidence follow-up.** The Herdr encoder reproduced the archived counts at 32 primary exact candidate keys. Nine of 16 reviewed 3942 alleles had two ALT reads from one template, while all 16 reviewed 4007 alleles had two templates. The follow-up admitted zero labels. [Template and matched-positive audit](/t9k/mnt/.codex/artifacts/wes-alt2/v35-mechanism-IHMzxYV6/mechanism-results.md).

**Fixed-call development check.** Positive native-normal evidence removed 104 DNA and 90 DNA+RNA Round 4 SNV FPs with zero observed truth loss. The overlap cutoff lost 19 and 20 truth calls. The cohort review packet remains unresolved for label admission. [Paired replay and next decision](/t9k/mnt/.codex/artifacts/wes-alt2/v35-fixed-evidence-oEAvaq9o/fixed-evidence-results.md).

**Exploratory training check.** Four native evidence heads were trained on existing workflow labels. None passed the frozen gate. A constrained corrected-ALT2 follow-up reduced retrospective LL errors at retained recall and awaits an untouched evaluation. [Training results](/t9k/mnt/.codex/artifacts/wes-alt2/v35-evidence-heads-RYK2o3Hc/exploratory-training-results.md).

**Native FD transfer.** The frozen head removed 13 DNA and 15 DNA+RNA corrected-ALT2 FP proxies and retained all baseline HighConf calls on the same-donor FD panel. [Technical transfer results](/t9k/mnt/.codex/artifacts/wes-alt2/v35-seqc2-fd-SZNFCgg9/seqc2-fd-results.md).

**Full native FD and residual audit.** Both modes passed the full-territory technical gate with all baseline HighConf calls retained. The head removed 189 DNA and 202 DNA+RNA corrected-ALT2 FP proxies. Same-donor WGS corroborated normal ALT support in 237 of 258 unique removed proxies and 38 of 386 retained proxies. The result supports the fixed comparator and the next focus on local tumor haplotype and mapping context. G1 and production qualification remain held. [Full FD results and evidence decision](v3.5-seqc2-fd-residual-results.md).

**Pilot decision after tumor WGS recurrence.** IL and NS tumor WGS reproduced support in 1 of 318 residual proxies and 36 of 38 HighConf controls. The secondary FD WGS check reproduced none of the 295 proxies with covered bilateral zero ALT. Prioritize WES-specific error and mapping diagnostics before proposing cohort label changes. The official matched pilot requires admitted supplements, a qualified target workload and a released scoring packet. [Pilot decision and results](v3.5-fd-pilot-decision.md).

**Fixed WES context result.** The added rule removed 7.1% and 6.6% of residual proxies and lost one HighConf call in each mode. It did not pass the prespecified screen. All 53 corrected-ALT2 HighConf alleles reached discovery in both modes, and most misses were already classified as Reference. Prioritize score calibration feasibility and low-support representation diagnostics. Keep the current frozen head and official release gates. [Context results and score audit](v3.5-fd-wes-context-results.md).

**LL-frozen score replay.** The rule retained all called truth but reduced FD residual corrected-ALT2 proxies by 1.8% in DNA and 4.8% in DNA+RNA. The conditional IL DNA panel saw no change. Most existing FD truth misses were confidently scored Reference. Keep the frozen head, prioritize low-support representation and training exposure, and retain the official execution hold. [Replay and missed-truth result](v3.5-ll-score-replay-results.md).

**Archived model input trace.** Both modes carried two active ALT templates for all 13 shared FD Reference misses. The frozen checkpoint replay reproduced their classes and swapping the paired pre-cap REF counts flipped none. Prioritize a bounded low-support training packet with matched exposure. The current exact development subset and official handoff remain insufficient. [Input trace and preflight](v3.5-fd-input-trace-results.md).

**Cohort low-support recount.** Of 2,119 released Somatic leads, 84 across 32 patients had corrected tumor ALT two, at least two templates, and covered normal zero. Same-sample matching yielded 30 pairs on trainer chromosomes, and only 11 across six patients matched actual pre-cap ALT two. Two strict pairs passed the optimizer's native feature-reader smoke. The proposed strict split has nine fit and two held pairs, so broaden evidence matching before training. [Cohort evidence and runtime checks](v3.5-cohort-low-support-results.md).

**Expanded strict dual-ALT2 matching.** The 1,799 released pre-cap ALT2 leads yielded 40 native eligible positives. The primary and broader same-sample searches yielded 19 strictly matched pairs from 10 patients. Native optimizer sampling loaded and collated two expanded pairs. Evidence overlap remains the constraint on a patient-level training comparison. [Expanded strict results](v3.5-dual-alt2-expanded-results.md).

Supersedes v3.4 as the working design. v3.4 remains the base specification for
all sections not changed here.

**Revision 2 (2026-11-21):** the five-sample cohort extension (4060/4072)
overturns the 3-sample cap conclusion. The weighted cohort is ~1.50 M primary
rows (11.4 % of Reference), 4007 was an outlier low, and the 2,000/1,500 caps
are withdrawn in favor of 20,000/10,000 with sample balancing. Exposure is no
longer the binding constraint; sample balance is.

**Base:** [`dataset-preparation-v3.4.md`](dataset-preparation-v3.4.md).
**Pilot handoff:** [Design record](wes-alt2-pilot-design.md),
[specification](wes-alt2-pilot-spec.md), and [implementation tickets](tickets/README.md).
**Evidence:** [`P01_CONCLUSION.md`](/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_dataset_v3_4_trial_20261120/P01_CONCLUSION.md)
and the trial-root JSONs (`p01_candidate_coverage.json`,
`p01_native_precap.json`, `p01_primary_yield.json`).

---

## 0. Why v3.5

The 1–3 sample trial is complete:

- Production candidate streams for 3942/3812/4007;
- native RefCall ALT2 eligibility and `precap` evidence;
- the joint native × `precap` distribution and the first yield measurement.

The results change the dataset design:

1. The native RefCall ALT2 pool is **mostly phantom** in 3942/3812 (75–80 %
   `precap` ALT0) and **real** in 4007 (53 % `precap` ALT2).
2. The v3.4 caps are **3–10× too high** for `EVO_ALT2_5_12` and **60–500× too
   high** for `EVO_ALT2_ge12`.
3. `EVO_ALT2_ge12` is not a viable stratum.
4. The normal DP≥20 / ALT=0 veto is the dominant attrition, especially in 4007.
5. After the `precap` filter, the candidate-matched fraction is 47–97 %, not the
   raw 0.5–1.5 %.
6. The measured supplement is **<2 % of the Reference pool**; exposure is the
   next design decision.

**Revision 2 (five-sample extension):**

7. 4060/4072 yield **40,531 / 44,403** primary rows; 4007 was an outlier low.
8. The 5-sample weighted cohort is ~25,894 primary rows/sample, ~1.50 M for 58
   samples, or **11.4 %** of the Reference pool; with the sensitivity view
   ~1.90 M (14.0 %).
9. The 2,000/1,500 caps are withdrawn; **20,000/10,000** with sample balancing
   is the new cap proposal.
10. Exposure is no longer binding; **sample balance** is the new constraint.

---

## 1. P0.1 evidence summary

Native ALT2 by `precap` tumor ALT:

| Sample | Native ALT2 | ALT0 | ALT1 | ALT2 | ALT≥3 |
|---|---:|---:|---:|---:|---:|
| 3942 | 19,118 | 14,343 (75.0 %) | 1,907 | 1,413 (7.4 %) | 1,455 |
| 3812 | 23,389 | 18,777 (80.3 %) | 2,219 | 1,454 (6.2 %) | 939 |
| 4007 | 18,626 | 1,476 (7.9 %) | 4,268 | **9,933 (53.3 %)** | 2,949 |

Achievable primary yield (normal/RNA vetoes applied):

| Sample | `EVO_ALT2_5_12` | `EVO_ALT2_ge12` | `precap_alt2_other` | Total |
|---|---:|---:|---:|---:|
| 3942 | 563 | 43 | 281 | 887 |
| 3812 | 522 | 14 | 314 | 850 |
| 4007 | 1,807 | 67 | 1,198 | 3,072 |

Normal attrition in `EVO_ALT2_5_12`:

| Sample | Normal supportive | Weak | Uninformative (DP<20) | ALT observed | RNA ALT | Primary |
|---|---:|---:|---:|---:|---:|---:|
| 3942 | 441 | 129 | 84 | 191 | 24 | 563 |
| 3812 | 308 | 224 | 187 | 146 | 28 | 522 |
| 4007 | 772 | 1,178 | 2,310 | 1,644 | 528 | 1,807 |

Candidate-matched fraction of the primary: 47 % / 63 % / 97 %.

After joining the **existing** release annotations (`GNOMAD_AF`, `COSMIC_ID`,
`COSMIC_CNT` in `three_class.rescue.vcf.gz`), the final primary is:

| Sample | `EVO_ALT2_5_12` final | `EVO_ALT2_secondary` final |
|---|---:|---:|
| 3942 | 557 | 318 |
| 3812 | 512 | 323 |
| 4007 | 1,795 | 1,263 |

gnomAD AF >0.001 and COSMIC recurrence ≥5 remove only **1–3 %**. No fresh
database lookup is needed; the native NoConsensus pool is already annotated in
the rescue VCF.

Five-sample final yield:

| Sample | `EVO_ALT2_5_12` | Secondary | Primary | Sensitivity | Total |
|---|---:|---:|---:|---:|---:|
| 3942 | 557 | 318 | 875 | 146 | 1,021 |
| 3812 | 512 | 323 | 835 | 304 | 1,139 |
| 4007 | 1,795 | 1,263 | 3,058 | 3,516 | 6,574 |
| **4060** | **32,329** | **8,202** | **40,531** | 8,359 | 48,890 |
| **4072** | **31,389** | **13,014** | **44,403** | 11,402 | 55,805 |

Weighted 58-sample cohort: **~1.50 M** primary (11.4 % of Reference);
**~1.90 M** with sensitivity (14.0 %).

---

## 2. Revised selection strata

| Stratum | Evidence | ALT | VAF | DP | Cap/sample | Measured primary |
|---|---|---:|---|---:|---:|---:|
| `EVO_ALT2_5_12` | `precap` tumor DNA | 2 | `(0.05, 0.12]` | 20–39 | **20,000** | 557 / 512 / 1,795 / 32,329 / 31,389 |
| `EVO_ALT2_secondary` | `precap` tumor DNA | 2 | not in primary band | any | **10,000** | 318 / 323 / 1,263 / 8,202 / 13,014 |
| `EVO_ALT2_ge12` | retired | — | — | — | **0** | 43 / 14 / 67 / — / — |
| `ALT0/1/≥4`, indels | excluded | — | — | — | 0 | — |

- `EVO_ALT2_secondary` is the union of the old `precap_alt2_other` and the
  retired `EVO_ALT2_ge12` rows. It includes ALT2 sites with VAF ≤0.05 or with
  DP outside the primary band. It is broader and larger than the old ge12.
- Caps are sample-balance maxima, not quotas. The 4060/4072 over-cap rows remain
  in the superset with `over_cap`.
- The prior **2,000/1,500** caps are withdrawn, as are the 6k–12k / 4k–8k caps
  before them. The measured 5-sample yield requires the 20k/10k ceilings.
- **Exact caps are frozen after the P0.2 exposure/balance check.** No post-full
  edits.

---

## 3. Normal evidence

Primary selection is unchanged: `precap_nd_alt == 0` and `precap_nd_dp >= 20`
(`normal_supportive` or `normal_weak`). `normal_alt_observed` is excluded.

New:

- `normal_uninformative` (DP 1–19, ALT=0) is a **separate sensitivity view**, not
  part of the primary files. It is large in 4007 (39 % of the 5–12 % stratum)
  and must be reported, not silently pooled.
- `normal_unavailable` is excluded from the primary.
- The `normal_detection_limit_af` is carried per row; no "verified" claim.
- Measured sensitivity yield: **146 / 304 / 3,516 / 8,359 / 11,402**
  (5-sample total 23,727; candidate-matched 41 / 64 / 95 % on the three samples
  with candidate streams; all detection limits >0.1). Publication contract:
  [`NORMAL_SENSITIVITY_VIEW.md`](/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_dataset_v3_4_trial_20261120/NORMAL_SENSITIVITY_VIEW.md).

---

## 4. RNA

Unchanged: `rna_observed_alt` is excluded from the released views; RNA absence
is neutral; `REDI_CANONICAL` is recorded. RNA ALT removes 24/28/528 rows from
the 5–12 % stratum and 8/7/89 from the ge12 stratum.

---

## 5. Candidate membership

- The trial candidate-matched view is viable: 47–97 % of the `precap`-filtered
  primary rows are production candidates.
- The full build remains **input-stratified**; no 58-sample candidate
  generation.
- The raw candidate coverage (0.5–1.5 %) was diluted by the phantom ALT0 sites;
  the `precap`-filtered comparison is the correct one.
- `candidate_matched` and `candidate_extrapolated` handoff flags remain as in
  v3.4.

---

## 6. Exposure design

Measured primary yield after the existing release annotations (5 samples):
**875 / 835 / 3,058 / 40,531 / 44,403** rows per sample.

The 5-sample weighted cohort is ~25,894 primary rows/sample, **~1.50 M** for 58
samples, or **11.4 %** of the Reference pool; **~1.90 M** with the sensitivity
view (14.0 %). The no-cap post-hard share is ~18 %.

| Design | Cohort rows | Share | Post-hard |
|---|---:|---:|---:|
| No cap | ~1.50 M | 11.4 % | ~18 % |
| 20 k / 10 k caps | ~1.05 M | 8.3 % | ~13.3 % |
| 10 k / 5 k caps | ~0.60 M | 4.9 % | ~7.8 % |
| 5 k / 2.5 k caps | ~0.34 M | 2.9 % | ~4.6 % |

Exposure is **no longer the binding constraint**. The 10 % post-hard target is
met by the no-cap cohort and by the recommended 20 k / 10 k caps. The
matched-prior anchor subsample is not required for 10 %; it becomes an optional
higher-share (15–20 %) arm.

Recommendation: 20 k / 10 k caps, full anchor pool (~13.3 % post-hard). The
remaining binding constraint is **sample balance**: 4060/4072 dominate, and the
PRJNA298330 samples contribute <1 k each.

The full arithmetic and cap options are in
[`EXPOSURE_DESIGN.md`](/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_dataset_v3_4_trial_20261120/EXPOSURE_DESIGN.md).

---

## 7. Project representativeness

The 5-sample extension is 2 PRJNA298330 + 3 PRJNA298376. **4007 is an outlier
low**; 4060/4072 yield 40 k/44 k. The weighted cohort is ~1.50 M primary
(11.4 %); the range is ~50 k (3942-like) to ~1.70 M (4072-like). The remaining
49 PRJNA298376 samples are unsampled; the per-sample cap and a sample-balanced
sensitivity analysis are required.

---

## 8. gnomAD/COSMIC attrition — done with existing annotations

The native NoConsensus pool is already annotated in
`three_class.rescue.vcf.gz` (`GNOMAD_AF`, `COSMIC_ID`, `COSMIC_CNT`,
`GNOMAD_RESCUE`, `COSMIC_RESCUE`, `REDI_CANONICAL`). No fresh database lookup
is needed.

- Join by exact `(chrom,pos,ref,alt)`; 384,712/384,712 native sites joined
  across the five samples.
- gnomAD AF >0.001 and COSMIC recurrence ≥5 remove only **1–3 %**
  (per-sample detail in `cohort_yield.json`).
- `GNOMAD_AF`-absent sites are `not_found` (not AF=0) and remain eligible with
  that state.
- Final primary: 875 / 835 / 3,058 / 40,531 / 44,403; secondary
  318 / 323 / 1,263 / 8,202 / 13,014.
- Caps: **20,000** and **10,000** per sample as sample-balance maxima.

---

## 9. P0.1–P0.4 status

| Item | Status |
|---|---|
| P0.1 candidate coverage | **done** (`p01_candidate_coverage.json`) |
| P0.1 native × `precap` | **done** (`p01_native_precap.json`, `p01_primary_yield.json`) |
| P0.1 gnomAD/COSMIC attrition | **done** (existing release annotations) |
| P0.2 exposure / planner | Split-aware cap projection complete. Actual planner/miner exposure on admitted exact keys remains open. |
| P0.3 label-risk audit | Existing evidence packets reviewed. The held handoff has zero admitted labels. |
| P0.4 consumer merge dry run | Held on label admission. Existing-label engineering tests have separate receipts. |

---

## 10. Gates

- **G0.5 trial review:** P0.1 conclusion accepted; v3.5 is the revised design.
- **G1 full build:** requires the gnomAD/COSMIC attrition, the frozen caps, the
  exposure design (small-effect vs matched-prior), the project-precision
  decision, and the P0.2–P0.4 results.
- **G2 merge / G3 training:** unchanged from v3.4.

### SNV pilot recall gate

Compare each treatment against its matched control at operating points fixed
before scoring the pilot. Assess DNA and DNA+RNA separately. A treatment
advances only if it reduces ALT2 false positives and recovers at least as many
ALT2 truth SNVs and at least as many overall truth SNVs as its control in
each arm.

Define the ALT2 truth group once from frozen, model-independent tumor read
evidence in the declared scoring territory. Include eligible truth SNVs missed
by the control or treatment. Report the truth denominator and the exact alleles
gained and lost for each arm. This pilot gate compares observed counts. Set the
statistical recall-preservation margin for independent confirmation after
establishing that panel's eligible ALT2 truth count and before scoring it.

### Weak-negative admission for the first SNV training pilot

In addition to the v3.5 selection screen, require affirmative evidence against
a real tumor somatic allele for each weak negative admitted to training. This
can come from a reproducible alignment artifact or independent tumor evidence
with sufficient sensitivity at the suspected VAF. Record the evidence and
admission decision by canonical allele. Native RefCall, zero normal ALT at
DP 20, and absence of RNA or database support are screening observations.
Keep rows with unresolved evidence available for the P0.3 label-risk audit
and exclude them from the first pilot's training views.

### First SNV training pilot comparisons

Run three matched-step training arms: continue on the approved anchors, add
audited hard negatives, and add the same negatives plus independently
supported low-ALT positives matched on depth and assay. Use one starting
checkpoint, fixed candidates and features, and the same optimization schedule.
Match realized negative exposure across the two treatment arms.

Include a frozen-model comparator with a decision rule fitted to model score
and read evidence on separate development data. Apply the SNV pilot recall
gate to each comparison.

Scale a training intervention only if the same training arm passes the SNV
pilot recall gate and produces at least 20% fewer ALT2 false positives than
the strongest frozen-model comparator that passes that gate, separately for
DNA and DNA+RNA. Report the absolute counts and relative reduction for each
arm. If the comparator already has zero ALT2 false positives, the training
intervention cannot demonstrate an incremental reduction in that arm. This
threshold governs scaling from the pilot. Independent confirmation has its
own acceptance criteria.

### Five-sample pilot feasibility gate

Use the five existing trial samples before training. Report screened rows,
exact production-candidate matches where available, admitted weak negatives,
independently supported matched positives, and planned training visits by
tumor depth band, sample, and project. Keep candidate membership and label
evidence explicit where they are unmeasured.

Set the pilot exposure after reviewing these counts and the pinned planner's
schedule. If the admitted examples are too sparse or concentrated for a
meaningful comparison, hold training and extend evidence collection first.

If the five samples yield too few independently supported low-ALT positives,
first consider one additional training-eligible WES sample. Prioritize
independent evidence for the needed positives, then assay and depth match and
representation of the undercovered strata. Verify patient and replicate
identities before selection and exclude samples assigned to development or
confirmation. Measure the incremental matched-positive yield and depth
coverage before expanding further.

An independent external WES training source is a fallback for exploratory
analysis only. Keep its examples and results separate from the primary pilot
and from the scaling and confirmation decisions.

#### Screened yield and candidate overlap

The trial exports reconcile to 89,702 screened primary rows on chr2–chr20.
The table shows exact-allele joins for the three existing production
candidate streams, with both sources reporting two tumor ALT reads. Depth
bands use the v3.5 `precap` depth. A blank candidate stream leaves membership
unmeasured for that sample.

| Sample | Screened | Candidate ALT2, DP ≤16 | DP 17–19 | DP 20–39 | DP ≥40 | Candidate ALT2 total |
|---|---:|---:|---:|---:|---:|---:|
| PRJNA298330_3942 | 875 | 26 | 15 | 260 | 74 | 375 |
| PRJNA298330_3812 | 835 | 12 | 12 | 325 | 178 | 527 |
| PRJNA298376_4007 | 3,058 | 66 | 83 | 1,744 | 1,064 | 2,957 |
| PRJNA298376_4060 | 40,531 | — | — | — | — | — |
| PRJNA298376_4072 | 44,403 | — | — | — | — | — |
| Total measured overlap | | 104 | 110 | 2,329 | 1,316 | 3,859 |

The measured overlap contains 214 rows below DP 20 and is concentrated in
4007 (2,957 of 3,859). The exports carry screening evidence. Affirmatively
admitted negatives, independently supported matched positives, and planned
visits remain unmeasured. Feasibility remains open.

Read-only replay used GRCh38, Python 3.15.2, the published trial
`cohort_yield.py` rules, and an exact `CHROM, POS, REF, ALT` join within sample.
The SHA-256 digest of the eight-input checksum listing is
`0bc63d2bd0b3df61770caf077bd2565ac98e7305413afb03da9914073bcca736`.
The listing follows the table's sample order, sorts filenames within each
sample, and uses `<sha256>  <sample>/<filename>` lines with a trailing newline.
Inputs are each sample's `precap_native_alt2.annotated.tsv.gz` and the
`candidate_keys.tsv.gz` files for the first three samples.

### Pilot runtime qualification

Use a dedicated EvoSomatic_Continuous checkout based on
`99025ef2dd279c007c91b21a9baebea3377d1f9e`. Qualify the staged example-tree
reader and its materialized index first. Compare against the packed reader on
the same sampler plan and require identical allele keys, batch order and
feature arrays. Check catalog and source identity, and keep the packed path
available for features the tree cannot supply.

Evaluate block compilation and variable-length reads separately from the
reader change. The measured compute speedup is for the legacy model, and
variable-length reads change reduction order. Bind the model configuration
and checkpoint and verify score drift and decisions at the frozen operating
point before using those flags across all training arms.

Record first-batch, staging, training, mining and evaluation wall time. The
optimization report's 2.21× loader and 2.18× model-step measurements describe
different workloads. Measure launch-to-exit speed on the pilot runtime. Use
the local A40 for bounded qualification when it fits and the t9k automation
runner for larger resource needs after quota and server admission checks.

The pilot checkout is
`/t9k/mnt/.codex/worktrees/evosomatic-wes-alt2`, branch `wes-alt2-pilot`.
It contains the opt-in example-shard payload reader, variable-length reads,
and Phase 3 block compilation. The full tree index and trainer binding still
need integration and comparison against actual Phase 3 batches. The existing
packed reader remains the default. A two-shard reader check matched all 64
payload comparisons and all 16 capped comparisons. A one-shared-GPU t9k
server dry run passed quota and admission via the direct in-cluster route.

---

## 11. What remains unchanged from v3.4

- Inputs, coordinate/allele/label contracts, Stage A native eligibility,
  EvoSomatic `99025ef`, gnomAD 0.001, RNA policy, output/handoff schemas, merge
  options, validation, evaluation context and the 58-sample candidate-generation
  prohibition.
- The superset and ablation structure, with the v3.5 strata/caps substitution.
- The `EVO_ALT2_ge12` name is retained only as a retired label in the superset
  for provenance; it carries no cap.

---

## 12. Decisions still open

1. Caps: **20,000/sample** for `EVO_ALT2_5_12`, **10,000/sample** for
   `EVO_ALT2_secondary`, as sample-balance maxima. The 2,000/1,500 proposal is
   withdrawn.
2. Whether to publish the `normal_uninformative` sensitivity view (5-sample
   total 23,727; recommended as a separate view).
3. Exposure: full anchor pool at ~13.3 % post-hard with the 20 k/10 k caps; the
   matched-prior is an optional 15–20 % higher-share arm.
4. Sample balance: 4060/4072 dominate; report per-project/per-sample
   contributions and a sample-balanced sensitivity analysis.
5. Cohort: 5 samples accepted; 4007 is an outlier low; 4060/4072 high; the
   remaining 49 PRJNA298376 samples are unsampled.
6. Merge point (G2) and training/evaluation release (G3) remain as in v3.4.

## 13. Original DeepSomatic archive and the next exploratory step

The 63-alias archive encodes the same cohort DNA reads using a separate
candidate and tensor pipeline. Keep the approved weak-label set, frozen
SEQC2 comparator, and existing fit and release gates. The next bounded
study checks the same twelve matched ALT2 alleles in both encoders.
Before making any new held-out claim, verify donor aliases and contig
membership against the training index and the starting checkpoint.

[Comparison results](v3.5-deepsomatic-comparison-results.md) ·
[Fixed-candidate feasibility](v3.5-fixed-candidate-encoder-spec.md) ·
[Donor and contig exposure ticket](tickets/24-verify-donor-and-contig-exposure.md).

### Evidence update after the native DeepSomatic LL comparison

Continue the v3.5 pilot using completed native DeepSomatic LL/IL
comparisons and a targeted workflow-intermediate audit. All 63
archive QC reports have reconciled. The native LL stage join found
that most EvoSomatic FP alleles were also scored by DeepSomatic and
classified as Reference or Germline. The archive has a different
nomination threshold and channel count. The next comparison
uses exact paired alleles and preserves the original LL/IL scopes.

[Integrated evidence and plan](v3.5-deepsomatic-native-and-archive-review.md) ·
[Completed LL/IL comparison and reuse ticket](tickets/25-reuse-completed-deepsomatic-ll-il.md) ·
[Workflow intermediate reuse](v3.5-workflow-deepsomatic-reuse.md).

### Targeted omitted-control pilot

Nine same-specimen count matches were found. Five kept comparable
ALT and normal evidence in prepared EvoSomatic inputs. The frozen
checkpoint called Reference on all five omitted rows and Somatic
on all five matched approved positives. Retain these as diagnostics
and continue to gate omitted-label admission. Prioritize omissions
the model misclassifies under controlled observed inputs for any
further review. [Targeted results](v3.5-omitted-control-results.md).

### Frozen omission review

All 40 remaining count-eligible omissions were scored. Four of the
26 model-input-comparable rows were called Somatic. One shows
opposing ALT and REF observations in every ALT-bearing template.
The four remain unresolved. The matched-supplement preflight holds.
The approved-cache-only exposure comparison used its own exploratory
authorization.
[Hard-control review](v3.5-hard-omission-review-results.md).


### Approved-cache Reference exposure result

Two matched Reference substitutions across two donors changed zero
Somatic decisions in the archived LL DNA, LL DNA+RNA and IL DNA replay.
Shared continuation increased false-positive proxies in all three panels.
Keep the matched-supplement preflight held and close the approved-cache
pilot at the measured dose. Prioritize exact candidate-to-score tracing
across both encoders and preserve omitted DeepSomatic calls for
diagnostics. [Paired result and next decision](v3.5-approved-exposure-results.md).


### Exact DeepSomatic encoder trace

The 22-allele diagnostic traced missing archive examples to the native
candidate floor. In-band exact tensors rose from 1/10 at the archive
floor to 10/10 at the WES floor. Explicit import below both floors
restored image creation. Restoring the ALT support in these imported
images required a separate fraction change. A WES score comparison
requires its seven model-native channels and verified retained evidence.
Use the archived LL/IL call discrepancy to select both false positives
and low-support HighConf controls. [Exact encoder results](v3.5-fixed-candidate-encoder-results.md).


### Original checkpoint donor exposure

The 152,131-step checkpoint matches the original formal run's best
checkpoint byte for byte. Its realized sampler counters and authenticated
training index confirm two coverage visits on every logical row,
including 107,174 rows from the two training aliases of donor 3812.
Exclude this donor from held-out claims. The approved-cache continuation
excluded the reserved donors from new exposure under its frozen ledger.
[Checkpoint lineage and exposure](tickets/24-verify-donor-and-contig-exposure.md).


### Paired native scoring result

The frozen raw DeepSomatic disagreement rule removed 545 LL DNA and 472
LL DNA+RNA ALT2 false-positive proxies. It also removed 39 protected
HighConf calls in each mode, with 38 shared losses. The rule failed the
recall gate. LL scoring reproduced archived native probabilities on the
parity probes. IL contributes final-stage evidence and its raw probabilities
remain unavailable. Within a bounded LL evidence sample, normal ALT
support and discordant tumor templates were more frequent in the proxy
group. Use these signals to motivate a matched diagnostic before any new
intervention. Official training and release remain held.
[Paired scoring results](v3.5-paired-scoring-results.md).


### Template concordance and covered normal evidence

The frozen joint rule passed the technical recall gate on LL DNA, LL
DNA+RNA and IL DNA, removing 5/852, 3/802 and 1/6 corrected ALT2 FP
proxies with zero HighConf losses. The two signals were jointly
observable on only 160 and 121 LL baseline proxies. Keep the rule as
an exploratory diagnostic and preserve the official fit and release
holds. Diagnose the remaining score disagreement by evidence
availability before choosing another intervention.
[Results](v3.5-template-normal-results.md).

### Priority for the next training dataset

The fixed-score template replay measured post-processing. The next v3.5
deliverable is a versioned training supplement from workflow intermediates.
The hypothesis is that exclusion rules left the training index short of
low-support negative variants that resemble WES false positives. At two
source ALT observations, the 5% Reference-admission ceiling requires source
depth of at least 40. The inventory found 4,377,699 source RefCall rows at
depth 20–39 without approved labels. Among the 11-alias exact archive probe,
8,408 RefCall rows ended as NoConsensus and had no training-index row.
These counts establish a gap in selected source strata. Biological class
and coverage of individual error mechanisms still need examination.
[Workflow intermediate inventory](v3.5-workflow-deepsomatic-reuse.md).

1. Join source RefCall and workflow NoConsensus by specimen alias and
   exact normalized GRCh38 allele. Bind biological donor identity for
   split checks. Compare evidence strata with approved labels and the
   physical EvoSomatic training index. Start with source ALT two and
   depth 20–39, then check why each row was omitted and retain
   evidence from the other callers and modalities.
2. Recover a donor-balanced sample of uncovered strata. Use archived
   LL/IL error characteristics to select strata and cohort samples
   to supply training candidates. Prepare and score candidates with
   the frozen EvoSomatic checkpoint to verify nomination, model-visible
   evidence, and hardness. Use high Somatic scores to prioritize review
   and retain a score-independent audit sample.
3. Use RefCall, NoConsensus and archive class zero for nomination.
   Admit a supervised label only where the source and read evidence
   support it. Preserve verified Germline separately from Reference
   and keep unresolved or contradictory cases unlabeled. Start from
   the four existing high-scoring omissions and broaden the review
   across donors and evidence strata.
4. Stage admitted labels and compatible exact feature rows in a separate,
   checksummed supplement. Regenerate only selected missing features.
   Measure yield and attrition by donor, depth, model support and error
   mechanism, and preserve comparably weak true-positive controls and
   donor split boundaries. A future fit can isolate the supplement
   through matched exposure and a frozen recall gate.

The initial 40-row screen yielded 26 model-comparable omissions and
four Somatic argmax candidates. Those four remain unresolved. The approved
cache pilot replaced two unique Reference rows and kept omitted variants
outside fitting. That result applies to the tested resampling dose.
Training remains held while the supplement is prepared and qualified.
[Hard omissions](v3.5-hard-omission-review-results.md) ·
[Approved-cache pilot](v3.5-approved-exposure-results.md).


### Workflow supplement nomination result

The broader workflow review recovered 48 score-blind nominees across
12 donors. Forty-one were model-ready and two were scored Somatic with
actual model ALT2 and covered normal ALT zero. Each lacked adequate
tumor-template coverage for label admission. The exact hard-review queue
now has six unresolved alleles across three donors. Only three specimen
and depth cells in the probe had comparable cached Somatic controls.
The reviewed supplement remains a versioned evidence packet with zero
new supervised labels. [Results and queue](v3.5-supplement-review-results.md).

### Full weak-Somatic matching result

The full cache scan found one exact approved weak-Somatic match for
six hard workflow omissions. Dropping the chromosome constraint
within each aliquot yielded the same pair. Other eligible normal DNA
donors showed exact ALT recurrence at five loci. No case resolved to
a supervised label. Keep the versioned omission packet available for
dataset preparation and hold the matched-supplement fit.
[Matching and evidence review](v3.5-hard-control-match-results.md).

### Library provenance and weak-positive feasibility

The public accession audit could not bind capture and library protocols
to the exact local cohort libraries. Keep cross-donor matching closed.
HighConf template recounts in SEQC2 LL and IL established a pool of
possible within-library positive stress controls. Use that opportunity
to plan a frozen recall check with paired templates and a native model
recount. Preserve the current labels and the supervised fit hold.
[Accession audit](v3.5-library-provenance.md) ·
[Feasibility results](v3.5-library-thinning-results.md).

### Frozen within-library recall stress test

On 12 fixed HighConf keys per library, all nine conditioned occurrences
with model-visible ALT two reached scoring and were classified Reference.
Six became Reference from unchanged Somatic while matching the tumor and
normal depth and ALT criteria. Use the paired evidence as an exploratory
technical recall safeguard against erasing weak true positives. The
six cohort omissions remain unlabeled and the supervised fit stays held.
[Frozen recall stress test](v3.5-within-library-recall-stress-results.md).

### Approved exposure and the weak-positive recall check

Both prior continuations restored the same four matched stressed positives
and increased ALT2 FP proxies in the unchanged archives. The two Reference
replacements changed no decision relative to the continuation control.
Use the paired continuation and both recall and FP outcomes for the next
qualified dataset intervention. The official fit remains held.
[Paired replay](v3.5-approved-exposure-recall-results.md).

### Germline omission scouts

The archive-conditioned and workflow-first depth scouts found 91 supported
Germline nominees absent from the frozen logical training cache. All 18
prespecified replay examples were called Germline. Use the wider workflow
as the nomination frame and the archive to audit its selection. Prioritize
actual model errors in the covered-normal-zero artifact stratum before
expanding Germline exposure. No new labels or fit were authorized.
[Archive scout](v3.5-germline-omission-scout-results.md) ·
[Workflow-first depth scout](v3.5-workflow-depth-germline-scout-results.md).

### Competing-placement audit

The six hard omissions provided no stable superior primary placement.
Four of five ALT-bearing templates with two usable overlapping mates
disagreed at the center, spanning two alleles. The covered-normal-zero
SEQC2 comparison shows that observed mate discordance covers few
archived proxies. Retain the six alleles as unresolved and keep the
supervised fit held. [Placement and mate evidence](v3.5-hard-omission-placement-results.md).

### Same-library no-change controls

Same-normal LL splits produced four Somatic scores at three loci.
None reached the matched-depth target stratum. A post hoc frozen
candidate-statistics residual probe removed two of those calls and
recovered six of nine conditioned exact-ALT2 HighConf calls. Reuse
the unchanged archive before choosing a model or dataset change.
The new label and supervised fit gates remain held.
[No-change and branch results](v3.5-normal-no-change-results.md).

### Unchanged-archive candidate-statistics audit

Candidate-statistics removal reduced ALT2 FP proxies in all three
archives and lost existing HighConf calls in all three. This identifies
a feature path to audit and fails the frozen recall requirement for
removal. Preserve the current model and trace evidence before proposing
a representation or training change.
[Paired archived results](v3.5-candidate-statistics-archive-audit-results.md).

### Candidate and encoder read provenance

The minimum query flank accounts for all 60 reconciled DNA-role ALT
gaps on the selected frame. Recounting candidate statistics on
encoder-eligible observations removed zero sampled proxies and lost
three HighConf calls. Retain the broader counts and use read eligibility
as dataset-review provenance. The observed gap does not qualify a
negative label or clear the supervised fit gate. Any subsequent
candidate-feature study must test recall and FP outcomes together.
[Provenance trace and fixed-weight probe](v3.5-candidate-read-provenance-results.md).

### Exact archive coverage of workflow omissions

Complete shard scans for the frozen score-blind frame found seven exact
single-ALT DeepSomatic examples among 575 workflow nominations, all
class zero. None of 48 review selections emitted an exact image.
The existing SEQC2 LL and IL truth joins also show that the candidate
RefCall, ALT2 and reference-genotype rule can capture HighConf positives.
Retain workflow-first nomination and use the raw archive as an optional
technical view. The missing hard-negative hypothesis remains open, and
neither the archive nor the caller rule qualifies a new label.
[Exact coverage and truth controls](v3.5-omission-archive-coverage-results.md).

### Cross-library SEQC2 technical control

Holding the tumor-role half fixed and switching between SEQC2 normal
libraries changed eight of 105 paired exact scores from Somatic and
added none. Every removed call gained model-visible normal depth.
Only one paired key met the frozen weak-support criterion, and it was
Reference in both arms. Retain the control for technical evaluation
and hold supervised release. A later acquisition-mechanism comparison
needs prospectively screened support overlap and matched normal evidence.
[Cross-library results](v3.5-cross-library-control-results.md).

### Pre-scoring feasibility gate

The frozen archive supports 11 mechanical positive–proxy pairs
per LL mode and zero in IL. The two LL modes share the same 14
eligible HighConf alleles. The technical control has zero
same-band pairs across both normal partners. The six reviewed
cohort omissions have one approved weak-positive match and
zero qualified negative labels. Keep the existing archives for
technical evaluation. A new scoring or supervised comparison
needs a prospectively adequate support frame and positive and
negative evidence for its intended endpoint.
[Pre-scoring feasibility](v3.5-pre-scoring-feasibility-results.md).

### Molecular support and weak-positive retention

The six unresolved omissions have 12 ALT-bearing templates in 12
distinct paired endpoint families. No MI or RX tags were present.
Fresh local indexes reproduced the older-index results. Among 17
support-eligible native HighConf positives, nine have a single
ALT-bearing template and four of those are already called Somatic.
Retain molecule and opposite-mate evidence for review, avoid an
unconditional two-template rule, and keep all six labels unresolved.
[Molecular support audit](v3.5-molecular-support-results.md).

### Review-only handoff and cache exclusion

The six unresolved omissions now have exact-key review records
with null training targets. A read-only replay verified their
absence from the approved labels, physical common metadata and
the logical train, validation and test indexes. The expected known
Somatic control was recovered. Keep the current supervised release
held and bind any future audit to its own label and cache snapshot.
[Review-only handoff results](v3.5-review-only-handoff-results.md).

### Approved-cache shallow exposure capacity

The exact checkpoint train index supplied ten model-supported
shallow positive anchors. Three model-only exposure blocks
narrowed to one after native recount. The remaining approved
Reference opportunities share one positive and donor. Both dry-run
arms collated in the EvoSomatic optimization worktree. This frame
does not provide a broader, non-reused sampling dose than the
earlier trial. Keep the official fit and unresolved supplement held.
[Approved shallow preflight](v3.5-approved-shallow-exposure-preflight-results.md).

### Approved anchor expansion across corrected depth strata

The broader native dual-ALT2 frame added two model-eligible positives
with corrected depth below 20. Their model cells provide one and
zero compatible Reference alleles, so the experiment remains limited
to one verified block from one donor. Depth overlap is the observed
constraint. A separate read-only prescreen identified three donors as
potential whole-template thinning controls. Keep this prospective
technical experiment separate from natural approved model inputs
and retain the fit hold.
[Anchor expansion and technical prescreen](v3.5-approved-anchor-expansion-results.md).

### Three-donor technical thinning

The fixed 32-template draw produced target model support in one
donor's random and conditioned arms. Both were Reference, as were
all unchanged approved anchors. The matched donor has 24 native
Reference comparators in the corresponding support band. This is
a technical panel of baseline misses, with no opportunity to
estimate retention of previously recovered positives. Use a
prespecified baseline-called stratum and score-blind realized
support check for any further recall intervention. Keep the
derived reads outside supervision and hold the fit.
[Technical thinning results](v3.5-cohort-template-thinning-results.md).

### Baseline-stratified technical retention

The unchanged frame called two of 13 approved anchors Somatic.
One baseline call matched the frozen weak-support endpoint and
changed to Reference. The other retained two native ALT templates
but lost one model-visible ALT and remained unscored. Three
matched baseline misses stayed Reference. Preserve the observed
retention failure as a technical regression case. In any new
thinning design, select on the actual encoder-supported evidence
and keep all derived reads outside the approved release.
[Paired retention and support lineage](v3.5-baseline-stratified-retention-results.md).

### Encoder-aware technical draws

The encoder-aware selection preserved two model ALT observations
in all six attempted draws and reached the prescribed support in
three. The same-case replay became Reference and one previously
unperturbed cohort miss became Somatic. No strict fresh LL or IL
retention anchors were available. Keep the preparation method for
technical regression, preserve the separate paired outcomes, and
leave the supervised fit and derived-read admission held.
[Encoder-aware technical results](v3.5-encoder-aware-thinning-results.md).

### Fixed-depth technical recall

Four untouched LL/IL HighConf anchors reproduced their baseline
Somatic calls. Whole-template depth-only thinning retained all four
at model DP 35. Replacing excess ALT groups with REF groups at the
same depth and unchanged normal retained one of four at model ALT
two. Keep the four pairs as technical regressions. The same-donor
result adds evidence for protecting real low-support positives and
leaves the FP mechanism and natural recall to the natural evidence
panels. Preserve eligible approved-cache controls and keep unresolved
RefCall and NoConsensus nominations outside supervision. The natural
matching and admission constraints continue to hold the official fit.
[Exact-depth paired outcomes](v3.5-matched-depth-alt-attenuation-results.md).

### Same-aliquot cross-chromosome exposure

After reserving the established primary donor, complete native
recounts found one additional exact-depth block on other
chromosomes of the same aliquot and zero with the same rules on
the anchor chromosome. The new block loaded in both arms in the
optimization worktree. The broader tumor depth sensitivity yielded
three blocks across two donors and increased depth imbalance.
There are two engineering blocks across two donors under the
archived and new exact support definitions. Keep the fit hold and
the existing no-admission decision for unresolved workflow sites.
[Cross-chromosome exposure results](v3.5-cross-chromosome-exposure-results.md).

### Broader-depth transfer preflight

The complete 20–39 candidate recount found four pooled blocks
from three donors, and only one same-band versus adjacent-band
block from one donor. Its two DNA-matched arms loaded in the
optimization worktree, with substantial RNA support imbalance.
The available cohort cannot support the proposed patient-separated
transfer comparison. Keep the exact-depth design and fit hold.
[Broader-depth transfer results](v3.5-broader-depth-transfer-results.md).

### RNA conflict at the transfer control

The six model RNA ALT observations on the same-band Reference
came from six reciprocal REF/ALT mate pairs, with zero ALT-only
templates. Existing targeted HISAT2 realignment retained REF
coverage with zero ALT at the locus. The exact historical
weak-label release approval reconciled separately from the
read disagreement. Keep this candidate in review and preserve
the current fit hold and recall regression panels.
[RNA evidence and release scope](v3.5-rna-allele-conflict-results.md).

### RNA mate-disagreement census

Six of nine RNA ALT-bearing native-eligible References carried
ALT only on read 2 of reciprocal mixed pairs. All six belonged
to one donor and one matched anchor. Existing targeted
realignment had zero ALT in the five loci with retained coverage.
Only two matched weak-positive anchors had usable RNA and neither
had RNA ALT. Preserve the signals for review and keep cohort-wide
admission and the official fit held.
[RNA mate-disagreement census](v3.5-rna-mate-discordance-census-results.md).

### Cross-library RNA recurrence

The read-2 disagreement pattern recurred at 17 Q20 RNA ALT
Reference loci in three additional donor libraries. All retained
coverage with zero ALT in targeted realignment. None passed the
prior corrected DNA gate. The expanded 36-anchor positive
frame produced no eligible Q20 RNA ALT comparison cells.
Keep the indicator for label review and preserve the exact-depth
plan and fit hold.
[Cross-library read evidence](v3.5-rna-cross-library-replication-results.md).

### Natural SEQC2 RNA-supported recall controls

Two LL HighConf alleles met the weak model DNA support frame
and carried native RNA ALT-only templates. Both were Somatic
and PASS in both archived LL modes, with matching DNA role
arrays. Freeze them as technical retention controls. IL remains
DNA-only in the existing archive. The LL controls add no
patient-independent cohort support. Keep the official fit held.
[Natural SEQC2 recall opportunities](v3.5-seqc2-rna-recall-opportunity-results.md).

### Approved ALT2 supplement for model testing

A by-reference exploratory package contains 34 released allele
rows across 12 aliquots and 10 donors. The two donor-grouped
subsets loaded in the optimization worktree. The original weak
labels and physical feature cache were reused. This provides a
start for a broad ALT2 exposure test. The official new-label
supplement and formal patient-level fit remain held.
[Trainable subset and launch guide](v3.5-approved-alt2-supplement-results.md).

### Larger approved ALT2 training reservoir and small paired fit

The training reservoir includes 611 approved Reference rows
with covered, model-normal ALT zero across eight donors. It
includes 53 shallow-model-tumor-depth rows across six donors.
The separate 12-pair approved exposure test completed both
matched continuations and LL/IL evaluations. It did not
establish a reduction in FP proxies versus the frozen
checkpoint at preserved recall. Keep the official new-label
admission and fit held.
[Training input and paired results](v3.5-approved-training-pool-and-exposure-test.md).
