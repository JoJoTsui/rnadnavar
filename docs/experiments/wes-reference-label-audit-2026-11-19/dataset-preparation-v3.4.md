# Dataset preparation v3.4

**Status: SUPERSEDED by [v3.5](dataset-preparation-v3.5.md) (2026-11-20).**
Retained as the base specification. Implementation held.
No dataset build, candidate generation, feature rebuild, training, prediction or
benchmark evaluation is authorized by this document. The first execution —
including the diagnostics below — requires a separate explicit operator release
and a frozen `diagnostic_policy.json`.

**Revision 2 decisions (2026-11-20):**

- Candidate generation is permitted for **1–3 trial samples only**. It is
  **forbidden for the 58-sample pool**.
- The first stage is a **lighter sample trial**: run 1–3 samples, compute the
  statistics, and review whether the plan needs an update or should proceed.
- The trial results are used to **extrapolate** candidate coverage and reference
  selection to the full dataset. The full build, if approved, is
  **input-stratified**, not candidate-matched; candidate coverage is an
  extrapolated estimate, not an exact full-pool join.
- The 58-sample full build is a later, separate decision and does not require
  full-pool candidate generation.

**Supersedes:** [`dataset-preparation-v3.3_trial.md`](../../obsolete/dataset_labelling/experiments_wes-reference-label-audit-2026-11-19/dataset-preparation-v3.3_trial.md)
as the working design. v3.3_trial and
[`dataset-preparation-v3.2.md`](../../obsolete/dataset_labelling/experiments_wes-reference-label-audit-2026-11-19/dataset-preparation-v3.2.md) remain historical
records.

**Parent audit:**
[`README.md`](/t9k/mnt/hdd/work/Vax/candidate_vcf/docs/experiments/wes-reference-label-audit-2026-11-19/README.md).
**Prior review:**
[`dataset-preparation-v3.2-review.md`](../../obsolete/dataset_labelling/experiments_wes-reference-label-audit-2026-11-19/dataset-preparation-v3.2-review.md)
(revision 2).

---

## 1. What this trial is

Build a reusable native-DeepSomatic-RefCall **Reference weak-label superset**
and a **1–3 sample trial** that estimates candidate coverage and selection
statistics. The trial is the only place where production candidate generation
is permitted.

The trial produces three views for the trial samples only:

1. **`candidate_matched_trial`:** native eligibility, EvoSomatic `precap`
   strata, conservative ambiguity vetoes, and exact membership in the trial
   samples' production-candidate stream. This is **trial evidence**, not a
   full-build view.
2. **`input_stratified`:** the same rules without the production
   candidate-membership requirement. This is the candidate for the full-build
   primary view.
3. **`native_stratified`:** native DeepSomatic ALT/VAF/DP strata instead of
   `precap` tumor strata. Ablation.

The approved Somatic, Germline and Reference anchors are unchanged. The
existing three-class dataset stays **as-is**; a selected view is merged with it
only at a later, separately versioned step.

“Weak” describes label provenance. Under the no-trainer-change path, every
selected row is a **fixed, integer, weight-1 Reference training label**. It is
not a soft label and is not independently verified biological truth.

The trial does not run mapping, variant calling or RNA realignment. Production
candidate generation is permitted **only** for the 1–3 trial samples. It is
forbidden for the 58-sample pool. The trial estimates candidate coverage by
sample, project and stratum; the full build applies that extrapolation to the
input-stratified selection and declares it as extrapolated. Candidate absence is
never interpreted as Reference evidence.

The full-build reference variants are therefore selected by the **trial-validated
input-stratified policy** applied to all 58 samples. The trial's
candidate-matched rows calibrate the expected candidate coverage and its
uncertainty; they do not constitute a per-sample candidate join for the full
pool.

### 1.1 Operator decisions carried into this trial

| Item | Decision |
|---|---|
| Candidate universe | Production candidate generation is permitted for **1–3 trial samples only** and is forbidden for the 58-sample pool. The trial's candidate-matched view is trial evidence. The full-build primary is input-stratified; candidate coverage is extrapolated and declared, never claimed as exact full-pool membership. |
| Trial staging | Lighter first trial: run 1–3 samples, compute the statistics, review whether the plan needs an update, then decide whether to proceed to the full input-stratified build. No training is authorized by the trial. |
| Exposure analysis | Start on the three named diagnostic samples. Compute exact Stage-A exposure on the full selected keys after the full build; hard-mining exposure before training is simulation only. |
| Integration | Supplement-only; existing three-class dataset as-is; merge later into a new versioned root. The primary merge uses the **input-stratified** view. The candidate-matched view is trial evidence and is not merged as a full dataset. |
| Benchmark | SEQC2 and HG008 are the **final benchmark**; the five reserved samples are **developmental**. State HG008's WGS / 5-SNV / no-RNA scope. |
| Label semantics | `workflow_derived_fixed_weak_label`; current consumer supervision is hard Reference with `label_weight=1`. A true sample-weight mechanism is a separate model-repository change. |
| gnomAD | Germline-conflict veto, not a label source. Primary `GNOMAD_AF > 0.001` excludes; missing resource state is never AF=0. |
| Normal evidence | Any observed normal ALT>0 excludes. Primary selection requires normal DP≥20 with ALT=0; DP≥30 is supportive, 20–29 weak. DP<20 is a separate sensitivity population, not silently pooled into the primary view. |
| RNA evidence | RNA ALT=0, zero depth and no RNA are not Reference evidence. QC-passed allele-matched RNA ALT>0 is ambiguous and excluded from all three views; it is not automatically Somatic. |
| Low-VAF objective | Declare before the full build whether ALT2/low-VAF sensitivity must be preserved. If required, a matched positive/unlabeled preservation arm is required regardless of supplement exposure. |
| EvoSomatic | Use `/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_Continuous` read-only, commit `99025ef2dd279c007c91b21a9baebea3377d1f9e`, for `precap` and feature construction. |

---

## 2. Inputs and preflight (read-only)

| Input | Path or required binding |
|---|---|
| Release root | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919` |
| Native VCFs | `<release_root>/<sample>/attempt001/native.vcf.gz` |
| Final three-class VCFs | `<release_root>/<sample>/attempt001/three_class.consensus.vcf.gz` (source of `THREE_CLASS_NATIVE_RATIONALE`) |
| Original normalized DeepSomatic VCFs | Resolve exact per-sample paths under `<release_root>/<sample>/attempt001/`; no ambiguous glob is permitted |
| Approved parquet | `<release_root>/handoff_review_20260921/cohort63.review.parquet` |
| Sample manifest | `<release_root>/handoff_review_20260921/cohort63.review.tsv` |
| Train pool | `<release_root>/cohort63_model_review_20260921/train_pool.review.json` (58) |
| Reserved pool | `<release_root>/cohort63_model_review_20260921/reserved.review.json` (5) |
| TD/DN/TR BAMs and indexes | Resolve from the release manifest and attempt001 layout into a hash-bound `resolved_input_manifest.json`; TD and DN are required, TR may be absent |
| WES capture BED | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/intervals/ukb.pad50.broad.pad50.union.bed` |
| Reference FASTA/FAI | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/references/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta` and its index |
| EvoSomatic evidence/feature code | `/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_Continuous` at `99025ef…`; record imported module paths and source hashes |
| Model consumer | `/t9k/mnt/hdd/work/Vax/models/EvoSomatic`; record commit, imported reader paths and cache-schema compatibility |
| Production candidate generator | Exact code checkout, commit, container/environment, config and reference bindings; required **only for the 1–3 trial samples**. Forbidden for the 58-sample pool. |
| Training/planner recipe | Exact config, code commit, batch counts, seeds and hard-mining settings; required before P0.2 |
| Round-4 development TP/FP evidence | Exact paths and hashes; required only for the scoped P0.3 known-positive diagnostic |
| gnomAD resource | Exact path, version, contig convention and field matching the release's `GNOMAD_AF`; required before P0.3 and full selection |
| COSMIC resource | Exact path/version and hotspot definition; required before P0.3 and full selection |
| REDIportal resource | Exact path/version and canonical-editing definition; required before P0.3 and full selection |
| Additional known-positive evidence | Optional, but any resource used in the audit must be hash-bound and anti-joined by `(sample_id, canonical allele)` |

All inputs are read-only. Do not modify any input VCF, parquet, BAM, BED,
reference or resource. Diagnostic outputs go to a separate immutable diagnostic
root.

Preflight must verify:

- exactly the 58 train-pool samples, with zero reserved or cohort-excluded
  samples; no required input may be silently omitted;
- sample, patient where available, project, tumor/normal pairing, modality and
  replicate identity; replicate or patient overlap is reported rather than
  treated as independent biological replication;
- original caller sample-column identity, contig naming, reference build and
  REF/FASTA concordance;
- one unambiguous original normalized DeepSomatic VCF per sample and exact
  indexes for every VCF/BAM;
- the actual imported `prepare_site`, cache reader, candidate generator and
  planner code, including working-tree/source hashes rather than commit alone;
- expected output disk, memory, BAM I/O and candidate-generation cost.

A missing resource or ambiguous binding needed by a diagnostic is a hard
preflight failure for that diagnostic, not a missing-value label observation.

---

## 3. Coordinate, allele and label contracts

### 3.1 External canonical key

The external canonical allele key is:

```text
(sample_id, CHROM, POS, REF, ALT)
```

`POS` is the **1-based VCF coordinate**. EvoSomatic `CandidateRecord.pos` is
0-based; store the derived `evo_pos_0based` separately and use it for consumer
stable-key joins. For the SNV-only release, `evo_pos_0based = POS - 1`.
Normalization, hashing, anchor anti-joins and candidate joins use the external
1-based key unless a field explicitly names the EvoSomatic convention.

Canonicalization is exact-allele, never position-only. REF is validated against
the declared FASTA. Canonical contigs are `chr1`–`chr22`, `chrX`, `chrY` and
`chrM`; alt, random and unplaced contigs are excluded. Physical split assignment
is chr2–chr20 train, chr21/chr22 valid, chr1 test, and other canonical contigs
outside the cohort split. Only chr2–chr20 enters any selected training file.

### 3.2 Release allele scope

The v3.4 superset and all selected views are **SNV-only**: biallelic canonical
ACGT with `len(REF)=len(ALT)=1`, REF!=ALT, no symbolic, spanning, multiallelic,
MNV, complex or indel allele. Excluded non-SNV records are counted explicitly;
they are not silently discarded.

Native caller ALT scope is ALT2 only. The trial candidate-matched and
input-stratified views additionally require `precap` ALT2; the native-stratified
ablation may contain `precap` ALT0/1/2/3 and never counts those rows as
`precap` ALT2 coverage. Native ALT0/1/3 and native/precap ALT>=4 are outside
every selected view. Indels require a separate design and are not backfilled
into any cap.

### 3.3 Label semantics

Every selected row carries:

```text
label = Reference
label_semantics = workflow_derived_fixed_weak_label
label_weight = 1
weak_label_source = native_refcall_v3_4
```

Reference is the model's non-Somatic/non-Germline training class under this
workflow, not a claim of independently proven homozygous-reference truth.

The current EvoSomatic VCF parser retains the FILTER-derived integer label, not
`WEAK_LABEL_SOURCE` or a sample weight. Therefore the INFO tag and sidecar are
provenance only. Any future soft label or non-unit loss weight requires a new
versioned consumer schema, sampler/loss implementation, fingerprints and tests;
it must not be simulated silently by duplication.

---

## 4. Output contract

Create a new immutable final root and a separate staging root. The **trial**
publishes to a trial root containing the 1–3 samples and the trial views; the
**full build**, if approved, publishes to a separate root containing the
58-sample input-stratified and native-stratified views. Refuse to overwrite a
non-empty final root. Publish by atomic rename only after all files, counts and
hashes validate; retain failed staging output separately for diagnosis.

Required files:

| File | Content |
|---|---|
| `resolved_input_manifest.json` | Exact trial-sample bindings (1–3) and, for the full build, the 58-sample bindings; sample/project/modality identity and input hashes |
| `diagnostic_policy.json` | Pre-diagnostic candidate/planner bindings, project-extension rule, audit sample sizes, decision rules and tolerances |
| `native_refcall_superset.tsv.gz` | All native-eligible SNV rows, evidence, candidate state and per-view selection dispositions |
| `reference_negatives_trial.tsv.gz` | Trial candidate-matched rows only (1–3 samples), one row per canonical allele |
| `reference_negatives_input_stratified.tsv.gz` | Full-build primary candidate: input-stratified rows, no candidate-membership requirement |
| `reference_negatives_native_stratified.tsv.gz` | Native-stratified ablation rows |
| `candidate_coverage_extrapolation.json` | Trial candidate-coverage estimates by sample/project/stratum, uncertainty, and the extrapolation rule applied to the full build |
| `excluded_ambiguous.tsv.gz` | Native and post-native exclusions with one primary disposition and all secondary flags |
| `selection_policy.json` | Evidence namespaces, exact bands/caps, candidate rule, normal/RNA/gnomAD/COSMIC rules, split-before-cap order, hash salt and policy version |
| `diagnostics_manifest.json` | P0.1–P0.4 output paths/hashes, diagnostic scope and project representation |
| `label_risk_audit.tsv.gz` | Audited selected and near-miss rows, evidence review, stratum and inclusion probability |
| `hard_anchor_manifest.json` | Approved parquet pointer/hash, 58 sample IDs, known-positive resources and zero-output-collision attestation |
| `summary.json` | Counts by stage, sample, project, view, stratum, native×precap band, variant type, split, normal/RNA/gnomAD tier and disposition |
| `provenance.json` | Commands, environments, imported source paths, code commits/hashes, input/output hashes and completeness checks |
| `handoff.json` | Consumer paths/hashes, schema/policy versions, view-specific flags and exposure scope |
| `README.md` | Method, counts, caveats, release status, merge instructions and residual label-risk limitations |

The superset and exclusion file can overlap for a post-native exclusion; for
example, a native-eligible gnomAD-common row remains in the superset and is also
listed with its exclusion. Each selected file is disjoint from
`excluded_ambiguous.tsv.gz`. `over_cap` is a selection disposition, not a claim
of biological ambiguity. Reconciliation is performed per view by canonical key,
not by summing overlapping file row counts.

### 4.1 Selected-row schema

At minimum, every selected file carries these typed fields in a fixed order:

```text
sample_id project_id CHROM POS REF ALT evo_pos_0based
label label_semantics label_weight weak_label_source
variant_type split selection_view candidate_membership candidate_policy_id
ds_alt ds_dp ds_sum_ad ds_vaf ds_gq ds_pl_ref ds_pl_het ds_pl_hom ds_gt ds_filter
native_reason native_stratum
precap_td_alt precap_td_dp precap_td_vaf
precap_nd_alt precap_nd_dp
precap_tr_alt precap_tr_dp precap_tr_vaf
td_modality_state nd_modality_state tr_modality_state
normal_vcf_state normal_vcf_alt_max normal_evidence_tier
normal_detection_limit_af normal_detection_limit_state
other_caller_state other_caller_alt other_caller_low_support
mutect2_alt mutect2_dp mutect2_vaf mutect2_filter
strelka_alt strelka_dp strelka_vaf strelka_filter
duplicate_exact_count
gnomad_af gnomad_state gnomad_version gnomad_field
cosmic_hotspot REDI_CANONICAL
capture_bed_overlap context_qc_state
stratum stratum_evidence rank selection_status selection_reason
```

Numeric missing values use a single declared null token; zero is never used as
a missing-value sentinel. The schema version, controlled vocabularies and
primary-disposition precedence live in `selection_policy.json`.

The superset additionally carries native eligibility, evidence completion,
`primary_disposition`, and one selection status/reason per view. A row can be
selected in more than one view; no single cross-view `selected` flag is used.

### 4.2 Handoff flags

```text
status=experimental_weak_label_supplement
label_semantics=workflow_derived_fixed_weak_label
training_label_weight=1
benchmark_informed=true
confirmation_eligible=false
stage_a_exposure_share=<computed or null>
hard_mining_exposure_share=null               # until realized training visits exist
exposure_scope=<pilot_estimate|full_planner|realized_training>
merge_point=<vcf|cache|loader|undecided>
training_ready=false

# trial handoff
primary_training_view=candidate_matched_trial
candidate_matched=true
candidate_match_scope=trial_samples_1_3_exact_allele
candidate_extrapolated=false

# full-build handoff
primary_training_view=input_stratified
candidate_matched=false
candidate_extrapolated=true
candidate_match_scope_full=not_measured_full_pool
```

The trial handoff uses `candidate_matched=true`; the full-build handoff uses
`candidate_matched=false` and `candidate_extrapolated=true`. The
native-stratified ablation uses `candidate_matched=false` and names its actual
view. `training_ready` changes only through a separate downstream release;
publication of the supplement does not authorize training.

---

## 5. Stage A — native eligibility and annotations

A row is `native_eligible` only when rules 1–11 hold. gnomAD and COSMIC are
subsequent selection annotations: their selection failures remain in the native
superset.

1. **Native reason.** The final `three_class.consensus.vcf.gz` record is
   `NoConsensus`, and exactly one parsed `THREE_CLASS_NATIVE_RATIONALE`
   decision token is `decision:conflicting_native_reference_alt` or
   `decision:insufficient_native_class_depth`. Exclude
   `insufficient_native_class_confidence`,
   `conflicting_reference_alt_evidence`, `no_native_negative_nomination`,
   `insufficient_native_germline_alt`, and every other reason.
2. **Original caller rejoin.** The exact normalized allele rejoins one original
   normalized DeepSomatic record with `FILTER=RefCall`. Missing, multiple or
   conflicting joins are explicit failures, not first-record fallback.
3. **Native genotype.** The tumor sample has `GT=0/0`; `PL` has three numeric
   values and `PL[0]` is strictly smallest; `GQ>=30`; `DP>=10`. Missing or
   non-numeric required fields exclude the allele with a typed reason.
4. **Allele and reference.** The record passes the SNV-only, canonical-contig,
   REF/FASTA and capture-BED-overlap contracts. Capture overlap is region
   membership, not a callability or mappability claim.
5. **Other-caller veto.** Mutect2/Strelka ALT>=2, or native `PASS`/`GERMLINE`,
   excludes the allele. Preserve per-caller FILTER/AD/DP/VAF where available.
   ALT=1 is retained as `other_caller_low_support` for sensitivity review.
   Record `other_caller_state` with observed-zero, observed-ALT,
   `present_no_ad`, `absent` and `not_exported` states rather than treating
   absence as support for Reference.
6. **Normal VCF.** Any available caller normal AD with ALT>0 excludes the
   allele. The normal sample is resolved by manifest, not column position.
   `normal_vcf_state` distinguishes observed-zero, observed-ALT,
   `not_exported`, `unavailable` and mixed evidence.
7. **gnomAD.** Annotate the exact canonical allele using the release-consistent
   version and field. `GNOMAD_AF > 0.001` excludes from primary selection as
   `gnomad_common`; equality remains eligible. `observed_af`, `not_found`,
   `resource_unavailable` and `ambiguous` are distinct states. Resource failure
   is never converted to zero. Sensitivity analyses at 0.0001/0.0004/0.01 reuse
   the stored AF and do not imply biological validation.
8. **COSMIC.** A declared COSMIC hotspot hit is flagged `cosmic_hotspot` and
   excluded from primary selection. A flag-only sensitivity view may be
   reported, but no hotspot is silently retained in the primary files.
9. **Native ALT.** Native DeepSomatic ALT=2 is required. Native ALT0/1/3 and
   ALT>=4 are excluded with separate reasons.
10. **Duplicates and anchors.** Exact duplicate records with identical evidence
    are collapsed with their count retained. Conflicting duplicate canonical
    keys are excluded as `duplicate_conflicting`; no evidence-maximizing merge
    is allowed. Anti-join every candidate to the approved parquet and every
    declared known-positive resource on the external canonical key. Collisions
    are excluded and counted; any collision remaining in a selected or merged
    output is fatal. Do not exclude a whole position because another ALT exists.
11. **Native values.** Preserve `ds_alt`, caller `ds_dp`, `ds_sum_ad`, GT, PL,
    GQ and FILTER. `ds_vaf = ds_alt/ds_sum_ad` when the denominator is positive;
    otherwise it is unavailable and the row is excluded from VAF-banded views.
    Caller DP is not replaced by `sum(AD)`.

`native_stratum` is:

- `ALT2_5_12`: reason `conflicting_native_reference_alt`, native ALT=2,
  `0.05 < ds_vaf <= 0.12`, and native DP 20–39;
- `ALT2_ge12`: reason `insufficient_native_class_depth`, native ALT=2,
  `ds_vaf > 0.12`, and native DP 10–19;
- otherwise `native_other`.

It owns the native-stratified ablation only. It is not substituted for the
`precap` strata used by the trial candidate-matched and input-stratified views.

---

## 6. Stage B — EvoSomatic evidence and ambiguity policy

For every native-eligible allele, compute `precap` with the actual Phase-1 read
extraction and `prepare_site` path from the pinned EvoSomatic checkout, using
the manifest-bound TD/DN/TR BAMs and reference FASTA. Evidence failures are
explicit `evidence_unavailable`; they are not zero-depth observations and cannot
enter a selected file.

Preserve:

```text
precap_td_alt precap_td_dp precap_td_vaf
precap_nd_alt precap_nd_dp
precap_tr_alt precap_tr_dp precap_tr_vaf
td_modality_state nd_modality_state tr_modality_state
normal_evidence_tier normal_detection_limit_af normal_detection_limit_state
```

`precap_td_vaf = precap_td_alt/precap_td_dp` when DP>0, otherwise unavailable.
Use the same denominator convention for tumor RNA VAF. This is raw sampler
evidence, not smoothed TN32 VAF or production-candidate membership.

Publish the full native-reason/native-stratum × `precap` ALT/VAF/DP joint table
per sample and project, including `precap` ALT0/1/2/3/>=4 and normal/RNA
conflicts. Native ALT2 counts alone are not evidence of model-input ALT2 yield.

### 6.1 Normal policy

- `precap_nd_alt > 0` → exclude from every primary and ablation view as
  `normal_alt_observed`, regardless of depth. This is a conservative veto, not
  an automatic Germline assignment.
- DP>=30 and ALT=0 → `normal_supportive`, primary-eligible.
- DP 20–29 and ALT=0 → `normal_weak`, primary-eligible.
- DP<20 with ALT=0 → `normal_uninformative`, excluded from all three released
  selection views and available only to a separately declared sensitivity view.
- Missing/failed normal extraction → `normal_unavailable`, not a zero and not
  primary-eligible.

For DP>0, record the 95% binomial read-sampling approximation:

```text
normal_detection_limit_af = 1 - 0.05**(1/DP)
```

For DP=0, emit null with `normal_detection_limit_state=undefined_zero_depth`.
This approximation assumes independent sampled reads and does not prove absence
of variation; overlapping mates, read correlation and sequencing error limit
its interpretation. No tier is called “verified.”

### 6.2 RNA policy

RNA absence is neutral, never a Reference criterion:

- no TR BAM → `no_rna_bam`;
- TR present with DP=0 → `rna_zero_depth`;
- DP>0 and ALT=0 → `rna_observed_zero`;
- QC-passed, allele-matched ALT>0 → `rna_observed_alt` and
  `selection_status=ambiguous_rna_supported` in all three released views.

RNA-supported rows are not automatically Somatic. Preserve `REDI_CANONICAL`
and report RNA-supported/editing strata separately. A sensitivity view may
include them only under a separately versioned policy and with the same hard
Reference semantics made explicit. RNA extraction failure is
`rna_unavailable`, not zero support.

### 6.3 Read/context diagnostics

Capture-BED overlap is not a callable mask. During P0.3 and the full-run audit,
report available substitution/trinucleotide context, repeat/mappability
annotations, MAPQ/BQ, strand and read-support summaries using the same read
extraction path. Compare the spectrum with the declared development error
population and report project/sample enrichment.

A new hard context mask is allowed only if a concrete artifact pattern is
observed and the mask is frozen in a new `selection_policy.json` before the
full run. No post-full mask or threshold editing is permitted.

---

## 7. Stage C — candidate membership and selection views

### 7.1 Trial candidate membership (1–3 samples only)

Run the frozen in-house DNA+RNA candidate generator **only for the 1–3 trial
samples** with the exact production windows/read filters and candidate policy.
The initial binding is the frozen `tumor_supported` superset: SNV ALT>=2,
VAF>=0, MQ>=10, BQ>=10 and `max_normal_vaf=1.0`; the actual config and code hash
are authoritative.

Candidate generation for the 58-sample pool is **forbidden**. The trial
estimates candidate coverage by sample, project and stratum; the full build uses
the input-stratified view and the extrapolation in
`candidate_coverage_extrapolation.json`.

Join candidates by exact external canonical allele. Retain position-only and
different-ALT overlap only as separate diagnostics. DeepSomatic TFRecord or
DeepSomatic training-mode candidates are not substitutes for the production
stream.

Trial candidate membership selects among independently native-eligible rows. A
production candidate absent from the native RefCall pool remains unlabeled; its
absence from RefCall is not a negative label.

### 7.2 Conservative selection prerequisites

All three views require:

- native eligibility and complete required evidence;
- SNV, native ALT2 and `precap_td_alt < 4`;
- chr2–chr20 training split;
- no approved-anchor or declared known-positive collision;
- gnomAD AF<=0.001 or a declared non-common observation state, with no resource
  failure;
- no COSMIC hotspot under the released-view policy;
- normal DP>=20 with ALT=0 and no normal-VCF ALT conflict;
- no RNA-supported ambiguity under the released-view policy;
- no unresolved duplicate, caller-join or extraction failure.

Apply these prerequisites and the training-split filter **before** ranking or
capping. chr1/chr21/chr22 and outside-split rows never consume a training cap.

### 7.3 View-specific strata

The trial candidate-matched and input-stratified views use:

| Stratum | Evidence | ALT | VAF | DP | Starting cap/sample/view |
|---|---|---:|---:|---:|---:|
| `EVO_ALT2_5_12` | `precap` tumor DNA | 2 | `(0.05, 0.12]` | 20–39 | 6k–12k |
| `EVO_ALT2_ge12` | `precap` tumor DNA | 2 | `> 0.12` | 10–19 | 4k–8k |

Use exact integer/rational comparisons rather than floating-point boundary
comparisons. With ALT=2 and integer `precap` depth, the first band is
DP 20–39, and the second effectively resolves to DP 10–16; the implementation
must still evaluate the declared VAF condition rather than replacing the policy
with an undocumented shortcut.

The native-stratified view uses `NATIVE_ALT2_5_12` and `NATIVE_ALT2_ge12` from
Stage A. It permits `precap` ALT0/1/2/3 because it tests native rather than
input-evidence selection; these rows never count toward `precap` ALT2 coverage.
It retains the `precap_td_alt < 4` protection and all normal/RNA/gnomAD/COSMIC
vetoes.

The trial candidate-matched view additionally requires exact
production-candidate membership for the trial samples. The input-stratified view
does not; its candidate-matched fraction is measured on the trial samples and
extrapolated to the full build. The native-stratified view does not require
candidate membership.

### 7.4 Ranking and caps

- Exact caps are chosen after diagnostics and frozen before the full run.
- Caps are maxima, not quotas; shortfalls and zero-yield samples are reported.
- No borrowing across samples, views, strata, normal tiers or weaker evidence
  populations.
- ALT0/ALT1 never backfill a `precap` ALT2 cap; native ALT3 and all ALT>=4 rows
  are excluded.
- Rank each view independently by ascending:

  ```text
  sha256(sample_id|CHROM|POS|REF|ALT|selection_view|dataset_v3_4_20261119)
  ```

  Store the full digest as `rank` and the salt in `selection_policy.json`.
- Eligible rows beyond a cap have `over_cap` for that view. Per-view statuses
  coexist in the superset; no single disposition overwrites another view.
- Do not impose an unexplained universal 500-row quality floor. The diagnostic
  policy defines yield-review triggers and actions using per-sample eligible
  counts, selected counts and selection probabilities. No sample is silently
  dropped for low yield.

There is no post-full threshold, cap, mask or salt editing. Any revision creates
a new dataset and policy version and repeats the required review.

---

## 8. Phase 0 — diagnostics and decision gates

Before execution, freeze `diagnostic_policy.json`, including audit sample sizes,
maximum tolerable measured ambiguity/error, candidate/planner bindings,
project-representation rule and all proceed/stop decisions. Diagnostic results
must not be used to rewrite the diagnostic rule retroactively.

The initial samples remain:

```text
PRJNA298330_3942
PRJNA298330_3812
PRJNA298376_4007
```

Two represent one project and one another. Before caps are frozen, every
train-pool project must be represented. If any project is absent, add at least
one sample selected by the predeclared deterministic project-extension rule
under the same diagnostic release. The three contrasting samples are not
assumed to estimate the cohort distribution without this check.

### 8.1 P0.1 — bidirectional candidate coverage

Run the production candidate generator and `precap` extraction. For each sample,
project, stratum and view report:

- native eligibility and the native×`precap` joint distribution;
- production-candidate ALT2 counts by `precap` ALT/VAF/DP;
- **candidate coverage:** exact eligible native candidates divided by all
  production ALT2 candidates in the declared stratum;
- **supplement relevance:** exact candidate-matched rows divided by all rows in
  each non-candidate-matched selection view;
- **post-cap candidate coverage:** exact selected candidates divided by all
  production ALT2 candidates in the stratum;
- counts absent from native RefCall, absent from production candidates, and
  present only at the same position with another ALT;
- development TP-like and FP-like/error-enriched coverage separately where the
  declared development evidence supports it.

The former 30%/10% coverage readings are not universal scientific gates. Any
operator threshold must be frozen before P0.1 and interpreted together with
post-cap coverage, error-stratified coverage, yield and label risk. A large
candidate fraction does not prove utility, and a small fraction does not prove
lack of utility.

The full build does not require a 58-sample candidate join. The trial estimates
candidate coverage on 1–3 samples; the full build applies the extrapolation in
`candidate_coverage_extrapolation.json` to the input-stratified selection and
reports the estimate and its uncertainty. A 58-sample candidate generation is
**forbidden**. If the trial cannot produce a defensible coverage estimate, the
full build is limited to exploratory `candidate_extrapolated=false` views with
`training_ready=false`.

### 8.2 P0.2 — exposure and optimizer-schedule arithmetic

On the diagnostic samples and at cap floor/ceiling, compute under the pinned
recipe:

- supplement share of Reference visits, all negative visits and all gradient
  examples;
- visits by sample, project, view and stratum;
- Stage-A rounds, total optimizer steps, Somatic revisits and estimated wall
  time;
- hard-mining visits under a named simulation checkpoint/config, explicitly
  marked as simulation.

`CoverageRoundPlanner` consumes negatives without replacement and allocates by
remaining natural ratio. Adding rows can therefore change rounds, steps and
Somatic repetitions as well as Reference share.

After full selection, construct the exact full-cohort Stage-A planner and record
`exposure_scope=full_planner`. Future hard-mining exposure remains
trajectory-dependent and null in the dataset handoff. After any separately
authorized training, join realized visits to the supplement stable-key list and
publish `exposure_scope=realized_training`.

If the target exposure is unreachable, choose a predeclared small-effect design,
a matched-prior design that subsamples anchors for **both** control and
treatment, or a redesigned arm. Do not subsample only the treatment arm. Include
a matched-step/matched-schedule control when the supplement changes the
optimization schedule.

### 8.3 P0.3 — label-risk audit

The audit has distinct estimands:

1. **Selected-row ambiguity/error:** draw a random stratified sample of actual
   selected rows across sample, project, view, native reason, `precap` stratum,
   normal tier, RNA state, gnomAD tier and substitution context. Record the
   sampling probability for every audited row.
2. **Near-miss comparison:** sample eligible over-cap and key exclusion strata
   to identify selection-induced bias.
3. **Known-positive RefCall miss rate:** among the declared round-4 ALT2 TPs,
   estimate the fraction with native RefCall and a confidence interval. Name
   this `known_TP_RefCall_miss_rate`; it is not the supplement false-label rate.
4. **Sensitivity distributions:** gnomAD thresholds, normal ALT>0 by DP tier,
   normal DP>=20/30/40, RNA-supported/editing overlap, context spectrum and
   native×`precap` disagreement.

Use the best available orthogonal/read-level evidence and blind reviewers to
selection status where practical. Report per-stratum and sampling-weighted
overall ambiguity/error with confidence intervals. State residual biological
uncertainty explicitly; gnomAD/normal sensitivity tables are not truth
validation.

The full-build release gate requires the predeclared pilot ambiguity/error
criterion and zero known-positive collisions in selected output. If independent
evidence cannot estimate the relevant error, leave it unestimated and hold the
primary hard Reference build for operator review rather than declaring a pass.

After full selection, repeat the audit on a new stratified sample of the actual
58-sample selected rows before publication. `label_risk_audit.tsv.gz` records
`audit_scope=pilot` or `audit_scope=full`, the frozen sampling probabilities and
non-overlapping audit keys. The full audit covers every project, view and
selection stratum and checks for distribution drift from the pilot. Its sample
size and acceptance/drift rules are frozen in `selection_policy.json`; a failed
full audit blocks publication rather than triggering post-hoc threshold edits.

### 8.4 P0.4 — consumer merge dry run

On the diagnostic samples:

- convert selected rows to the declared labelled-VCF representation with
  `FILTER=Reference` and a declared `WEAK_LABEL_SOURCE` header;
- exercise the actual consumer parser, canonicalization, cache writer and reader;
- verify external POS to EvoSomatic position conversion on known records;
- prove zero stable-key collisions and zero conflicting labels;
- compare anchor stable keys, labels, splits and per-site feature content/hashes
  with the approved anchor build;
- verify that supplement provenance remains recoverable through the sidecar even
  though INFO is not retained as a training weight;
- measure real merge cost and cache/catalog/fingerprint compatibility.

No full merge is approved until this dry run passes.

### 8.5 Trial review gate (G0.5)

After P0.1–P0.4, review:

- candidate coverage and its uncertainty by sample/project/stratum;
- the joint attrition funnel (native → SNV/split/BED → candidate → gnomAD →
  COSMIC → normal DP≥20 → RNA → `precap` ALT2);
- the label-risk audit and its confidence intervals;
- the exposure estimate at cap floor/ceiling;
- the consumer merge dry-run result.

Decide one of:

1. **Update the plan** and repeat the trial (new `diagnostic_policy.json`
   version; no post-hoc edits).
2. **Proceed** to the full input-stratified build under G1, with the
   extrapolated coverage declared.
3. **Stop** if the trial cannot support a defensible estimate.

No full build or training is authorized by the trial itself.

---

## 9. Stage D — merge and consumer qualification

The full-build input-stratified view is merged with the existing three-class
dataset only after the supplement is published and separately released for
merge. The trial candidate-matched rows are trial evidence; they are not merged
as a full dataset.

| Option | Requirement |
|---|---|
| VCF-level merge + full feature rebuild | Default first path. Use a new root; preserve anchors and validate post-build feature parity. |
| Cache-level concatenation | Requires a versioned tool, global stable-key uniqueness, shard/catalog/fingerprint rebuild and reader-equivalence tests. |
| Loader-level multi-source | Requires explicit model-repository changes and source/weight/fingerprint semantics; not assumed by this plan. |

Regardless of the choice:

- Use a new versioned root and separate staging; never overwrite anchor derived
  VCFs or caches.
- Verify anchor derived VCFs are byte-identical to the parquet-derived anchors
  before merging.
- After feature construction, verify anchor stable keys, labels, splits and
  feature content/hashes, not only VCF bytes.
- Do not re-run `cohort63_prepare_evosomatic_inputs.py` against the merged root;
  it opens targets with mode `"w"` and asserts counts equal the parquet.
- Add `WEAK_LABEL_SOURCE=native_refcall_v3_4` to merged supplement rows and
  declare the INFO field. Ship the canonical supplement key list and schema in
  `handoff.json`; do not claim the INFO field changes supervision.
- Run all applicable `label_qc.py` Tier-A checks, including R1, in report-only
  mode. Every exemption must be named and justified. Any cleaning creates a new
  supplement version and repeats collision/count/policy validation; anchors are
  never silently cleaned.
- Only chr2–chr20 enters the new training subset. chr1 and chr21/chr22 caches
  remain unchanged and do not influence cap selection.
- Publish `training_ready=false` until downstream scientific release.

---

## 10. Validation

### 10.1 Artifact acceptance

Full-run acceptance requires:

- exactly the 58 train-pool samples in the resolved manifest and summary, with
  zero reserved or cohort-excluded samples; zero-yield samples remain visible;
- all required project groups represented in diagnostic review;
- zero selected/merged approved-anchor or known-positive collisions and zero
  duplicate canonical keys within any selected file;
- every trial candidate-matched row is exactly present in the 1–3 sample
  production-candidate stream; the full-build input-stratified handoff declares
  `candidate_matched=false`, `candidate_extrapolated=true` and
  `candidate_match_scope_full=not_measured_full_pool`;
- no candidate generation was run for the 58-sample pool;
- every selected row passing native eligibility, conservative prerequisites and
  its declared view/stratum;
- no native ALT0/1/3, no selected `precap` ALT>=4, no non-SNV and no indel;
- no selected-row normal ALT conflict, normal DP<20, normal-unavailable evidence
  or RNA-supported ambiguity;
- no selected row outside chr2–chr20 and no non-training row consuming a cap;
- caps respected independently per sample/view/stratum, with every shortfall
  and selection probability accounted;
- native, selected, over-cap, post-native excluded and native-ineligible counts
  reconciled by canonical key for each view despite overlapping audit files;
- full native×`precap`, project, substitution/context, normal/RNA/gnomAD
  sensitivity, trial candidate-coverage and extrapolation-uncertainty tables
  present;
- selected-row label-risk audit and its confidence intervals present, with the
  predeclared decision recorded;
- original caller, native, final three-class, BAM/index, BED, FASTA, annotation
  resource, candidate input and approved release hashes unchanged;
- deterministic canonical decompressed content for identical inputs, code and
  frozen policy, plus deterministic file hashes under the declared compressor
  settings;
- atomic publication with output row counts, checksums and a completion marker.

Any failed precondition or validation stops execution. Do not silently relax a
rule, treat missing evidence as zero, or fill a cap from another population.

### 10.2 Required focused checks before full execution

The implementation must include focused fixtures/tests for:

- 1-based external POS versus 0-based EvoSomatic stable keys;
- exact-allele versus position-only/different-ALT candidate joins;
- duplicate-identical versus duplicate-conflicting records;
- gnomAD equality at 0.001, missing resource versus not-found allele and DP=0
  normal detection limit;
- normal/RNA missing, zero-depth, observed-zero and observed-ALT states;
- ALT2/VAF/DP integer boundaries and no ALT0/1 backfill;
- split filtering before ranking, proving chr1/chr21/chr22 cannot change the
  selected chr2–chr20 set;
- per-view coexistence of selected/over-cap/excluded dispositions;
- anchor anti-join and known-positive collision rejection;
- consumer INFO provenance not being misrepresented as a sample weight;
- deterministic rerun and complete-file reconciliation.

These are implementation verification requirements, not authorization to run
the 58-sample build or model training.

---

## 11. Evaluation context and scientific acceptance

- **Final benchmark:** SEQC2 and HG008.
- **Developmental:** the five reserved samples and any separately declared
  development population required by the model repository's sample-count
  contract.
- HG008 is WGS, an 8-bin engineering panel, 5 eligible SNVs, 0 eligible indels,
  no RNA. State that scope; do not present it as a WES or RNA benchmark.

Training and evaluation remain separately held. Before their release, freeze:

- the control/treatment arms, exact recipe/config/code, seeds and semantic
  candidate population;
- checkpoint selection, calibration and operating-point policy;
- the primary intervention endpoint: **ALT2 FP reduction at fixed ALT2 recall**,
  including the recall-preservation margin and statistical analysis;
- matched-step/matched-schedule controls where dataset size changes the planner;
- the positive-preservation arm if ALT2/low-VAF sensitivity is required;
- all subgroup safety margins and evaluation outputs.

The trial does not train. After the trial review, the operator selects the
training arms. The minimum credible set for the full-build comparison is:

1. approved anchors only, same-recipe control;
2. input-stratified supplement (full-build primary candidate);
3. native-stratified supplement (ablation);
4. optional candidate-matched calibration arm, only if a separate 1–3 sample
   candidate-matched training run is authorized.

The matched positive/unlabeled preservation arm remains available when required
by the declared product objective.

Match sample/stratum sizes and optimization schedules where necessary to
isolate evidence-namespace and candidate-membership effects. Keep normal-tier,
RNA-supported inclusion and gnomAD threshold analyses as sensitivity arms, not
post-hoc replacements for the primary policy.

Accuracy promotion follows the model repository contract: at least 10 declared
development samples by three seeds, identical semantic candidate keys/labels/
sample universe across paired seeds, paired site-level Somatic AP 95% confidence
interval excluding zero, and the same direction in at least two of three seeds.
The five reserved samples alone do not satisfy that sample-count requirement.

Report:

- paired Somatic AP and the frozen ALT2 operating-point endpoint;
- exact ALT2 TP/FP/FN and overall Somatic recall;
- ALT>=4 and indel protection;
- Germline FP and retention on the existing Reference manifold;
- calibration/reliability and Brier score under the frozen calibration policy;
- per-sample and per-project outcomes, with sample-clustered sensitivity where
  site counts are dominated by a subset of samples;
- SNV/indel, native-reason, `precap`, normal-evidence and RNA-stratified results;
- realized supplement exposure by stable key;
- DNA-only and DNA+RNA sensitivity where separately released.

A precision gain is reported together with its recall and calibration tradeoff.
No threshold, cap or arm is revised after final benchmark evaluation without a
new version and a new explicit release.

---

## 12. Execution and release gates

### G0 — diagnostic release

Requires exact input/resource bindings, candidate/planner code and configs,
`diagnostic_policy.json`, project-extension rule, label-audit design and budget.
Implementation, including P0.1–P0.4, remains held until this gate is explicitly
released.

### G0.5 — trial review

Requires P0.1–P0.4 outputs, the joint attrition funnel, the candidate-coverage
extrapolation and its uncertainty, the label-risk audit, the exposure estimate
and the consumer dry run. The review decides: update the plan and repeat the
trial, proceed to the full input-stratified build, or stop.

### G1 — full-build release

Requires the G0.5 decision to proceed, the predeclared label-risk decision, the
input-stratified caps and selection policy, the low-VAF objective and
positive-preservation decision, and a frozen `selection_policy.json`. It does
**not** require 58-sample candidate generation, which is forbidden.

### G2 — merge release

Requires complete artifact validation, successful consumer dry run,
cache/schema compatibility, anchor feature parity, merge budget and a new
versioned merge root.

### G3 — training/evaluation release

Requires frozen arms, seeds, schedules, calibration, endpoints, safety margins,
positive-preservation decision and benchmark evaluation budget. Dataset or merge
publication does not release this gate.

---

## 13. Decisions still open

### Before G0

1. Exact gnomAD/COSMIC/REDI resources, BAM manifest bindings, candidate
   generator and planner recipes, and round-4 diagnostic inputs.
2. The 1–3 trial samples (default: 3942, 3812, 4007) and the
   project-representation check.
3. `diagnostic_policy.json`: audit sample sizes, tolerable measured
   ambiguity/error, coverage/yield review rules, exposure targets, trial-review
   criteria and the extrapolation method/uncertainty.
4. P0.1 candidate-generation budget for the trial samples only; P0.2 simulation
   budget; P0.3 review resources; P0.4 merge-dry-run environment.

### Before G1

1. Exact input-stratified caps per sample/stratum and per-sample/project
   yield-review action.
2. The candidate-coverage extrapolation rule and its uncertainty, as approved at
   G0.5.
3. Exact sensitivity-view scope (normal DP<20, RNA-supported, gnomAD and COSMIC)
   and whether any such additional view is published; the primary policies in
   Sections 6–7 are not reopened.
4. Whether ALT2/low-VAF sensitivity is required; if yes, the matched
   positive/unlabeled preservation source and arm.
5. Any concrete context mask justified by P0.3.
6. If exposure is unreachable: small-effect, matched-prior or redesigned arm.

### Before G2

1. Merge point: VCF-level default, cache-level or loader-level.
2. Merge compute/storage budget and exact anchor feature-parity procedure.

### Before G3

1. Seeds, development population, matched-step controls, calibration and exact
   ALT2 recall-preservation/safety margins.
2. Positive-preservation arm implementation if required, and DNA-only/DNA+RNA
   evaluation scope.
3. Training and final benchmark evaluation budget.

---

## 14. Release condition

This document is a comprehensive working design, not an execution
authorization.

- Implementation — including the 1–3 sample trial and P0.1–P0.4 — requires an
  explicit G0 release.
- Candidate generation for the 58-sample pool is **forbidden**.
- The full build requires the G0.5 trial review, G1 and a frozen
  `selection_policy.json`.
- Merge requires G2.
- Training, prediction and benchmark evaluation require G3 and remain held.
