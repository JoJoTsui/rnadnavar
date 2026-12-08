# Dataset preparation v3.3_trial

> **Superseded by [`dataset-preparation-v3.4.md`](dataset-preparation-v3.4.md).**
> Retained as the historical v3.3_trial design record.

**Status: SUPERSEDED BY v3.4 (2026-11-19). Implementation remains held.**
No dataset build, feature rebuild, training, prediction or benchmark
evaluation is authorized by this document. The first execution — including the
optional trial diagnostics below — requires a separate explicit operator
release. The 58-sample full build additionally requires review of the trial
diagnostics and a frozen `selection_policy.json`.

**Supersedes:** v3.2 as the working design. v3.2 remains the historical record.
**Parent audit:**
[`README.md`](/t9k/mnt/hdd/work/Vax/candidate_vcf/docs/experiments/wes-reference-label-audit-2026-11-19/README.md).
**Review:**
[`dataset-preparation-v3.2-review.md`](dataset-preparation-v3.2-review.md)
(revision 2).

---

## 1. What this trial is

Build one additional artifact for the **58 train-pool samples** of the
cohort63 release:

- a native-DeepSomatic-RefCall **Reference weak-label supplement**, selected
  from the `NoConsensus` native pool after the original three-class gates.

It is **Reference-only**. The approved Somatic, Germline and Reference anchors
are unchanged. The existing three-class dataset stays **as-is**; the supplement
is merged with it at a later, separately versioned step.

The trial does not run mapping, variant calling, RNA realignment or candidate
generation in its main path. The only candidate-generation activity is the
optional P0.1 diagnostic below.

### 1.1 Operator decisions carried into this trial

| Item | Decision |
|---|---|
| Candidate-universe coverage | Omitted from the main path intentionally. The 3-sample P0.1 diagnostic is authorized but is **not a hard gate**. |
| Exposure analysis | Authorized on the same 3 samples (P0.2). |
| Integration | Supplement-only; existing three-class dataset as-is; merge later. Output path alongside v1 is acceptable; the merge point is still open. |
| Benchmark | SEQC2 and HG008 are the **final benchmark**; the 5 reserved samples are the **developmental** dataset. State HG008's WGS / 5-SNV / no-RNA scope. |
| gnomAD | Used as a **germline-conflict veto**, not a label source. |
| Normal evidence | Any normal ALT>0 excludes; DP≥30 supportive, 20–29 weak, <20 uninformative; detection limit recorded; no "verified". |
| EvoSomatic | Use `/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_Continuous` read-only, commit `99025ef2dd279c007c91b21a9baebea3377d1f9e`. |

---

## 2. Inputs (read-only)

| Input | Path |
|---|---|
| Release root | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919` |
| Native VCFs | `<release_root>/<sample>/attempt001/native.vcf.gz` |
| Final three-class VCFs | `<release_root>/<sample>/attempt001/three_class.consensus.vcf.gz` (source of `THREE_CLASS_NATIVE_RATIONALE`) |
| Original normalized DeepSomatic VCFs | `<release_root>/<sample>/attempt001/` caller outputs |
| Approved parquet | `<release_root>/handoff_review_20260921/cohort63.review.parquet` |
| Sample manifest | `<release_root>/handoff_review_20260921/cohort63.review.tsv` |
| Train pool | `<release_root>/cohort63_model_review_20260921/train_pool.review.json` (58) |
| Reserved pool | `<release_root>/cohort63_model_review_20260921/reserved.review.json` (5) |
| WES capture BED | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/intervals/ukb.pad50.broad.pad50.union.bed` |
| Reference FASTA/FAI | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/references/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta` |
| EvoSomatic code | `/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_Continuous` at `99025ef…` |
| gnomAD resource | to be confirmed (same version/field as the release's `GNOMAD_AF`) |

Read-only. Do not modify any input, VCF, parquet, BAM, BED or reference.

---

## 3. Output contract

Create a new immutable root. The exact path is not important; alongside v1 is
acceptable. Refuse to overwrite an existing non-empty root.

Required files:

| File | Content |
|---|---|
| `native_refcall_superset.tsv.gz` | All native-eligible rows, evidence fields, selection disposition |
| `reference_negatives.tsv.gz` | Selected training rows only, one row per canonical allele |
| `excluded_ambiguous.tsv.gz` | Exclusions with stage and explicit reason |
| `selection_policy.json` | Evidence namespaces, bands, caps, gnomAD/normal thresholds, hash salt, policy version |
| `hard_anchor_manifest.json` | Approved parquet pointer/hash, 58 sample IDs, zero-collision attestation |
| `summary.json` | Counts by stage, sample, stratum, variant type, split, normal tier, gnomAD tier, disposition |
| `provenance.json` | Commands, environments, code commits/hashes, input/output hashes |
| `handoff.json` | Consumer paths/hashes, schema/policy versions, experimental flags |
| `README.md` | Method, counts, caveats, release status, merge instructions |

Status flags in `handoff.json`:

```text
status=experimental_weak_label_supplement
candidate_matched=false
benchmark_informed=true
confirmation_eligible=false
exposure_share=<computed or null>
merge_point=<vcf|cache|loader|undecided>
```

---

## 4. Stage A — native eligibility

A candidate enters the superset only when all applicable rules hold.

1. **Native reason.** The final `three_class.consensus.vcf.gz` record is
   `NoConsensus`, and `THREE_CLASS_NATIVE_RATIONALE` contains
   `decision:conflicting_native_reference_alt` or
   `decision:insufficient_native_class_depth`.
   Exclude `insufficient_native_class_confidence`,
   `conflicting_reference_alt_evidence`, `no_native_negative_nomination`,
   `insufficient_native_germline_alt`, and every other reason.
2. **Original caller rejoin.** The exact normalized allele rejoins to the
   original normalized DeepSomatic VCF with `FILTER=RefCall`.
3. **Native genotype.** Original DeepSomatic `GT=0/0`; `PL` has three values
   and `PL[0]` is strictly smallest; `GQ>=30`; `DP>=10`.
4. **Allele.** Biallelic canonical ACGT; no symbolic or multiallelic allele;
   overlaps the WES capture BED on a canonical contig.
5. **Other-caller veto.** Mutect2/Strelka `ALT>=2`, or native `PASS`/`GERMLINE`,
   excludes the allele. Record `other_caller_state` as `absent`,
   `present_no_ad` or `not_exported`.
6. **Normal VCF.** Any available caller normal AD with ALT>0 excludes the
   allele. Record `normal_vcf_state` as `observed_zero`, `not_exported` or
   `unavailable`.
7. **gnomAD.** `GNOMAD_AF > 0.001` excludes the allele from selection as
   `gnomad_common`; keep the row in the superset with the flag. Sensitivity
   analysis at 0.0001/0.0004/0.01. Record the gnomAD version and field.
8. **COSMIC (optional).** A COSMIC hotspot hit is flagged `cosmic_hotspot`;
   exclude from selection unless the operator says otherwise.
9. **Native ALT.** Native ALT2 is the primary pool. ALT3 is **disabled** in
   v3.3_trial. ALT>=4 is excluded. ALT1 is disabled.
10. **Duplicates.** Duplicate canonical allele keys are rejected before
    ranking.
11. **Anchor anti-join.** Anti-join every candidate to the approved parquet on
    exact `(sample_id, CHROM, POS, REF, ALT)`. Any collision with a Somatic,
    Germline or Reference anchor is excluded as `approved_anchor_collision`.
    Do not exclude a whole position because another ALT exists.

`native_stratum` is the v3 band when its native-evidence conditions match
(`ALT2_5_12`: reason `conflicting_native_reference_alt`, ALT=2, VAF
`0.05–0.12`, DP 20–39; `ALT2_ge12`: reason `insufficient_native_class_depth`,
ALT=2, VAF>0.12, DP 10–19; otherwise `native_other`). It is provenance, not the
owner of the final EvoSomatic sampling bands.

`ds_vaf = ALT/sum(AD)`; `ds_dp` remains the caller DP and is not replaced by
`sum(AD)`.

---

## 5. Stage B — EvoSomatic evidence

For every native-eligible allele, compute `precap` with the actual Phase-1 read
extraction and `prepare_site` path from `EvoSomatic_Continuous` at `99025ef`,
using the manifest-bound TD/DN/TR BAMs and the reference FASTA.

Preserve:

```text
precap_td_alt precap_td_dp precap_td_vaf
precap_nd_alt precap_nd_dp
precap_tr_alt precap_tr_dp precap_tr_vaf
normal_evidence_tier
normal_detection_limit_af
```

`precap_td_vaf = precap_td_alt / precap_td_dp` when `precap_td_dp > 0`,
otherwise `unavailable`. This is the raw sampler VAF, not the smoothed TN32
feature.

### 5.1 Normal policy

- `precap_nd_alt > 0` → exclude from selection as `normal_alt_observed`,
  regardless of depth.
- `precap_nd_dp >= 30` and ALT=0 → `normal_supportive`.
- `precap_nd_dp 20–29` and ALT=0 → `normal_weak`.
- `precap_nd_dp < 20` → `normal_uninformative`.
- Record `normal_detection_limit_af = 1 - 0.05**(1/DP)` per row. Do not call any
  tier "verified".

The gnomAD veto is the orthogonal germline check; do not rely on normal ALT=0
alone.

### 5.2 RNA

Record `precap_tr_*` and the `REDI_CANONICAL` annotation. RNA is **not** a
Reference criterion and does not veto. It is retained for RNA-stratified
reporting and the audit's RNA sensitivity analysis.

---

## 6. Stage C — selection

### 6.1 Strata

| Stratum | Evidence | ALT | VAF | DP | Starting cap/sample |
|---|---|---:|---:|---:|---:|
| `EVO_ALT2_5_12` | `precap` tumor DNA | 2 | `(0.05, 0.12]` | 20–39 | 6k–12k |
| `EVO_ALT2_ge12` | `precap` tumor DNA | 2 | `> 0.12` | 10–19 | 4k–8k |

ALT3, ALT1 and indels are disabled in v3.3_trial. SNVs only.

### 6.2 Rules

- ALT0/ALT1 rows never backfill an ALT2 cap.
- `precap` ALT>=4 rows are excluded from the supplement.
- Caps are maxima, not quotas; shortfalls are reported per sample/stratum.
- No borrowing across samples, strata or weaker label tiers.
- Rank by ascending
  `sha256(sample_id|CHROM|POS|REF|ALT|dataset_v3_3_trial_20261119)` and take at
  most the exact cap per sample/stratum. Store the full digest as `rank`.
- Eligible rows beyond the cap remain in the superset with
  `selection_status=over_cap`.
- If production-candidate membership is not joined, the artifact is
  **input-evidence-stratified**, not candidate-matched.

The exact cap is set after the trial diagnostics and before the full run. Any
revision requires a new `selection_policy.json` version recorded **before**
full execution. There is no post-full threshold editing.

### 6.3 Optional diagnostics (authorized, not a hard gate)

On `PRJNA298330_3942`, `PRJNA298330_3812`, `PRJNA298376_4007`:

- **P0.1** — run the DNA+RNA in-house candidate generator; compute `precap` at
  the candidate sites; report native eligibility, the joint candidate ×
  `precap` ALT/VAF/DP distribution, and the eligible share of the candidate
  ALT2 regime.
- **P0.2** — compute the supplement's share of Reference visits under
  `CoverageRoundPlanner` and the hard-mining phase; report it at the cap floor
  and ceiling.
- **P0.3** — label-risk diagnostic: gnomAD distribution, normal ALT>0 by DP
  tier, RNA-editing overlap, and the RefCall false-negative estimate on the
  round-4 ALT2 TPs.

Proposed reading (the operator may treat this as advisory):

| Eligible share of candidate ALT2 regime | Reading |
|---:|---|
| ≥ 30 % | Proceed; native pool is a reasonable proxy |
| 10–30 % | Proceed only with a declared coverage limitation |
| < 10 % | Stop; redesign toward a candidate-matched arm |

If the supplement's share of Reference visits is below ~10 %, choose one:
small-effect design, matched-prior design (subsample anchors for **both**
arms), or a new positive arm. Do not subsample only the treatment arm.

---

## 7. Stage D — merge

The supplement is merged with the existing three-class dataset **after** the
supplement is published. The merge point is still open:

| Option | Cost | Note |
|---|---|---|
| VCF-level merge + full feature rebuild | ~6.6 h/sample × 58 ≈ 380 sample-hours | Recommended for the first release; no model-repo change |
| Cache-level concatenation | cheaper feature build; new tool | Must preserve shard/catalog identity |
| Loader-level multi-source | no feature rebuild | Model-repo code change |

Regardless of the choice:

- Use a **new versioned root**; never overwrite the anchor derived VCFs.
- Verify the anchor derived VCFs are byte-identical to the parquet-derived
  anchors before merging.
- Do not re-run `cohort63_prepare_evosomatic_inputs.py` against the merged root;
  it opens targets with mode `"w"` and asserts counts equal the parquet.
- Add a `WEAK_LABEL_SOURCE=native_refcall_v3_3_trial` INFO tag to merged rows,
  and ship the supplement key list in `handoff.json`.
- Run `label_qc.py` (R1 at minimum) or document the exemption.

Split protection: only training chromosomes (chr2–chr20) enter the new
training subset; chr1 (test) and chr21/chr22 (valid) caches remain unchanged.

---

## 8. Validation

Full-run acceptance:

- exactly the 58 train-pool samples; zero reserved or cohort-excluded samples;
- zero approved-anchor collisions and zero duplicate canonical keys;
- every selected row passes Stage A and its declared `precap` stratum;
- no ALT0/ALT1 backfill; no `precap` ALT>=4; no ALT3; SNV only;
- no training-row admission from chr1/chr21/chr22;
- caps respected as maxima; every shortfall accounted;
- selected, over-cap and excluded counts reconcile with file row counts;
- gnomAD and normal-tier sensitivity tables present;
- original caller, native, final three-class, BAM, BED, FASTA and approved
  release hashes unchanged;
- deterministic output for identical inputs, code and frozen policy;
- indels absent and explicitly documented as out of scope.

Any failed precondition or validation stops execution. Do not silently relax a
rule to reach a cap.

---

## 9. Evaluation context (recorded)

- **Final benchmark:** SEQC2 and HG008.
- **Developmental:** the 5 reserved samples.
- HG008 is WGS, an 8-bin engineering panel, 5 eligible SNVs, 0 eligible indels,
  no RNA. State that scope; do not present it as a WES or RNA benchmark.

Scientific acceptance remains downstream of dataset publication and requires a
same-recipe control retrain, ALT2 TP/FP reporting, ALT≥4 protection,
SNV/indel and normal-evidence-stratified results, and a native-stratified
versus input-stratified ablation.

---

## 10. Release condition

This document is **approved as a trial design**, not an execution
authorization.

- Implementation — including P0.1–P0.3 — requires an explicit operator release.
- The 58-sample full build requires review of the trial diagnostics and a
  frozen `selection_policy.json`.
- Training, prediction and benchmark evaluation remain separate, held actions.

---

## 11. Open decisions

1. Coverage acceptance threshold and whether P0.1 is advisory or a hard gate.
2. Exposure target; if unreachable, small-effect vs matched-prior vs new
   positive arm.
3. Merge point: VCF-level, cache-level or loader-level.
4. First-release scope: confirm SNV-only / ALT2-only / ALT3-off / indels-off.
5. gnomAD version and field; confirm 0.001 primary and the sensitivity set.
6. COSMIC hotspot: exclude or only flag.
7. RNA evidence: record `precap_tr_*` and `REDI_CANONICAL` (proposed yes; no
   veto).
8. Per-sample yield floor (proposed: flag below 500 selected rows).
9. HG008 scope: accept the WGS/5-SNV/no-RNA limitation or invest in a WES
   truth set.
10. Budget: approve P0.1–P0.3 first; approve the merge cost separately.
