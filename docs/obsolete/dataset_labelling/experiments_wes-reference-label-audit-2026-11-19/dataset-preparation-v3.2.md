# Dataset preparation v3.2: native RefCall weak labels with input-evidence-stratified selection

**Status:** design record, **held** until the operator releases it. This
specification supersedes the v3 execution design. No dataset build, feature
rebuild, training, prediction or benchmark evaluation is authorized by this
document.

**Scope:** construct two immutable artifacts for the 58 train-pool samples of
the cohort63 release:

1. a reusable native-DeepSomatic-RefCall **Reference weak-label superset**;
2. an EvoSomatic-specific Reference-negative **training subset**, selected only
   after EvoSomatic input evidence has been computed.

The design does not change approved Somatic, Germline or Reference anchors. It
does not run mapping, variant calling, RNA realignment or candidate generation.
It does not change model weights, losses, thresholds or trainer code. A
data-input adapter for the supplement is required, but that is data-preparation
work rather than a model change.

Parent audit:
[`README.md`](/t9k/mnt/hdd/work/Vax/candidate_vcf/docs/experiments/wes-reference-label-audit-2026-11-19/README.md). The superseded v3 design is retained at
[`dataset-preparation-v3.md`](/t9k/mnt/hdd/work/Vax/candidate_vcf/docs/experiments/wes-reference-label-audit-2026-11-19/dataset-preparation-v3.md) for history.

## 1. First-principles decision

A training example contains distinct objects that v3 conflated:

- **Allele identity:** normalized `(sample_id, CHROM, POS, REF, ALT)`.
- **Biological weak label:** assigned by a declared labelling workflow, not
  independently proven genotype truth.
- **Native caller evidence:** the values on which DeepSomatic's RefCall and the
  native three-class rejection were based.
- **EvoSomatic input evidence:** BAM observations and allele support computed
  by EvoSomatic's own read and feature policies.
- **Production candidate membership/evidence:** the inference-time candidate
  universe used for benchmark evaluation.
- **Sampling stratum:** a dataset-composition choice that must name the evidence
  distribution it is intended to adjust.

There is no source-independent ALT count. Alignment, read filtering, allele
normalization and support classification can produce different valid ALT/DP/VAF
values for one allele. The design therefore assigns each decision to an explicit
evidence namespace instead of declaring one count universally correct.

| Namespace | Authoritative use | Not authorized for |
|---|---|---|
| Original normalized DeepSomatic 1.9.0 VCF | Native RefCall identity and native-label eligibility | Claiming EvoSomatic observes the same ALT/DP/VAF |
| EvoSomatic `precap` | Sampler-aligned ALT/DP/VAF summaries and normal-evidence sensitivity | DeepSomatic label correction or production-candidate proof |
| EvoSomatic `candidate_counts` / TN32 | Separate model-facing candidate-statistic diagnostics | Silent substitution for `precap` sampler strata |
| Production candidate stream | Candidate-membership and benchmark coverage claims | Creating Reference labels by absence |

The terms `model_alt`, `model_dp`, `model_vaf` and unqualified `dna_alt` are not
used in the output contract.

## 2. Read-only evidence behind the revision

### 2.1 Original DeepSomatic values agree with native values

For `PRJNA298330_3942`, the original unnormalized DeepSomatic 1.9.0 VCF,
normalized VCF and native record were compared directly. The inspected values
were identical:

- `chr1:939477 G>T`: `AD=(36,2), DP=38, GQ=51, PL=(0,83,50)`;
- `chr1:941028 C>T`: `AD=(60,3), DP=63, GQ=53, PL=(0,60,54)`.

Both caller VCF representations contain only the tumor sample. Thus the native
values are caller-faithful at these loci, and the absent normal FORMAT fields
mean **not exported by this VCF**, not zero normal reads or zero normal ALT.
Every selected allele must nevertheless be rejoined to the original normalized
caller VCF during execution rather than relying on this spot check.

### 2.2 EvoSomatic code and configuration

The formerly documented worktree
`/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_continuous_hard_training_135m`
was not present. The available related checkout was:

```text
/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_Continuous
commit 99025ef2dd279c007c91b21a9baebea3377d1f9e
```

Its documentation identifies it as the final 135m project. Read-only inspection
established:

- the final recipe uses `candidate_stats="dna-rna"` and `pileup="dna-rna"`;
- `precap` is `[depth, ref, alt, other]`, computed after QC/support
  classification and before the 100-read selection;
- existing sampler strata use tumor `precap[0,0]` for depth and
  `precap[0,2] / max(depth, 1)` for raw VAF;
- candidate statistics are a separate 14-channel contract whose derived TN32
  VAF is smoothed as `(ALT+0.5)/(DP_CALLABLE+1)`;
- labelled VCF input is normalized and canonicalized, chromosome splits are
  assigned, and conflicting labels for one canonical candidate are rejected.

Relevant source locations in that checkout:

- `evosomatic/phase1_v2.py:234-313` — labelled VCF parsing, split assignment,
  canonical identity and conflict rejection;
- `evosomatic/phase1_v2.py:594-605,664-736` — `precap` construction;
- `evosomatic/packed_dataset_v2.py:258-265` — sampler depth/VAF strata;
- `evosomatic/pileup_schema_v4.py:53-56` — candidate-count fields;
- `evosomatic/tn_pileup_stats.py:249-280` — separate smoothed candidate-statistic
  VAF;
- `config/phase3_continuous_dnarna_two_rounds_final_135m.json:18-29` — final
  feature configuration.

### 2.3 Actual `precap` pilot audit

The deterministic v3 hash selected 100 SNVs per primary stratum in each proposed
pilot sample. The audit used the actual EvoSomatic read extraction and
`prepare_site` implementation, with tumor and normal BAMs and the declared
reference FASTA. It did not train or predict a model.

| Sample | Native stratum | n | `precap` ALT0 | ALT1 | ALT2 | ALT>=3 | Normal DP>=10, ALT0 | Normal ALT>0 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| PRJNA298330_3942 | `ALT2_5_12` | 100 | 86 | 6 | 6 | 2 | 91 | 7 |
| PRJNA298330_3942 | `ALT2_ge12` | 100 | 80 | 5 | 9 | 6 | 64 | 11 |
| PRJNA298330_3812 | `ALT2_5_12` | 100 | 86 | 6 | 5 | 3 | 89 | 7 |
| PRJNA298330_3812 | `ALT2_ge12` | 100 | 74 | 7 | 8 | 11 | 60 | 14 |
| PRJNA298376_4007 | `ALT2_5_12` | 100 | 18 | 21 | 52 | 9 | 65 | 28 |
| PRJNA298376_4007 | `ALT2_ge12` | 100 | 9 | 25 | 57 | 9 | 40 | 24 |

The mismatch is large and sample-specific. In 3942/3812, filling native ALT2
caps would mostly add `precap` ALT0 examples, not the intended ALT2 feature
regime. In 4007, native and `precap` ALT2 agree more often, but potential normal
conflicts are more frequent. This is a sampling-distribution finding, not proof
that the native Reference weak labels are universally wrong. The audit covers
SNVs only and must not be extrapolated to indels.

## 3. Artifact A: native RefCall Reference weak-label superset

### 3.1 Sample and anchor scope

Use exactly the 58 samples in `train_pool.review.json`. The five reserved
samples and three cohort-excluded samples are forbidden. A missing required
input for any train-pool sample fails preflight; it is not silently dropped.

Before selection, anti-join every candidate to the approved parquet on exact
`(sample_id, CHROM, POS, REF, ALT)`. Any collision with an approved Somatic,
Germline or Reference anchor is excluded as `approved_anchor_collision`. Do not
exclude an entire position merely because another ALT exists there.

### 3.2 Native eligibility

A candidate enters the superset only when all applicable rules hold:

1. Its native record is `NoConsensus` with an allowed native reason:
   `conflicting_native_reference_alt` or
   `insufficient_native_class_depth`. `insufficient_native_class_confidence`
   remains excluded.
2. The exact normalized allele rejoins to the original normalized DeepSomatic
   VCF with native `FILTER=RefCall`.
3. Original DeepSomatic `GT` is `0/0`; `PL` has three values and `PL[0]` is
   strictly smallest.
4. Original DeepSomatic `GQ>=30` and `DP>=10`. GQ>=30 is stated explicitly:
   excluding the native confidence reason makes the lower v3 GQ>=20 threshold
   ineffective for these strata.
5. REF/ALT are biallelic canonical ACGT, with no symbolic or multiallelic allele;
   the allele overlaps the declared WES capture BED on a canonical contig.
6. Mutect2/Strelka ALT>=2 or native `PASS`/`GERMLINE` excludes the allele.
   Their missing records remain expected and are not Reference evidence.
7. Normal ALT is zero wherever caller normal AD is present. Missing caller
   normal fields are recorded as `normal_vcf_not_exported` or
   `normal_vcf_unavailable`; they are not interpreted as no BAM reads.
8. Native DeepSomatic ALT2 is the primary pool. Native ALT3 is optional. Native
   ALT>=4 is excluded. ALT1 requires a separate source and labelling policy and
   is disabled in this release.
9. Duplicate canonical allele keys are rejected before ranking.

Native `ds_vaf` is `ALT/sum(AD)`; `ds_dp` remains the caller's DP and is not
silently replaced by `sum(AD)`. `native_stratum` is the corresponding v3 band
when all of its native-evidence conditions match, otherwise `native_other`.
Preserve the native rejection reason and native stratum as provenance, not as
the owner of final EvoSomatic sampling bands.

`normal_vcf_state` is `normal_vcf_observed_zero` when every available caller
normal AD has ALT=0, `normal_vcf_not_exported` when the DeepSomatic tumor-only
VCF supplies no normal value, and `normal_vcf_unavailable` for any other
missing-evidence case. `other_caller_alt` is the maximum available
Mutect2/Strelka ALT, or `.` when neither is available.

There is no final cap at this stage. After the evidence join, native-eligible
alleles whose `precap` ALT is 0 or 1 remain in the superset but cannot fill an
ALT2 training stratum later.

### 3.3 Label semantics

Every superset row carries:

```text
label = Reference
label_semantics = workflow_derived_fixed_weak_label
```

“Fixed” distinguishes the integer training label from a soft/weighted label.
It does not mean independently verified biological truth. “Hard negative” may
be used only after defining it in this sense; “negative anchor” is preferred in
paper text.

## 4. Artifact B: EvoSomatic input-evidence-stratified training subset

### 4.1 Evidence computation

For every eligible pilot allele, and for every eligible full-run allele after
pilot approval, compute EvoSomatic `precap` using the actual Phase-1 read
extraction and `prepare_site` path, the manifest-bound TD/DN BAMs and reference
FASTA. Preserve:

```text
precap_td_alt precap_td_dp precap_td_vaf
precap_nd_alt precap_nd_dp
normal_evidence_tier
```

For tumor DNA:

```text
precap_td_vaf = precap_td_alt / precap_td_dp  when precap_td_dp > 0
precap_td_vaf = unavailable                  when precap_td_dp == 0
```

This raw VAF follows the existing sampler convention. It is not the smoothed
TN32 feature VAF. Candidate-count/TN32 summaries may be reported separately but
are not silently substituted for `precap`.

### 4.2 Normal-evidence sensitivity policy

The primary selection applies an informative-normal veto:

- `precap_nd_dp >= 10` and `precap_nd_alt > 0`: exclude as
  `informative_normal_alt`;
- `precap_nd_dp >= 10` and `precap_nd_alt == 0`: `normal_verified`;
- `precap_nd_dp < 10`: `native_only`, not an invented zero and not an automatic
  rejection.

The threshold is part of the versioned selection policy. Normal verification is
additional evidence, not independent biological truth. A native-only versus
normal-verified sensitivity comparison remains available without adding sample
weights or changing the trainer.

### 4.3 Selection strata

The development starting bands are:

| Stratum | Evidence | ALT | VAF | DP | Starting cap/sample |
|---|---|---:|---:|---:|---:|
| `EVO_ALT2_5_12` | `precap` tumor DNA | 2 | `(0.05, 0.12]` | 20–39 | 6k–12k |
| `EVO_ALT2_ge12` | `precap` tumor DNA | 2 | `> 0.12` | 10–19 | 4k–8k |
| `EVO_ALT3_optional` | `precap` tumor DNA | 3 | `<= 0.12` | >=10 | 1k–2k |

The three-sample pilot must confirm or revise these bands and choose one exact
cap per enabled stratum before the full run. Any revision requires a new
`selection_policy.json` version recorded before full execution. There is no
post-full threshold editing.

Hard selection constraints:

- ALT0/ALT1 rows never backfill an ALT2 cap;
- `precap` ALT>=4 rows are excluded from this supplement;
- caps are maxima, not quotas; shortfalls are reported per sample/stratum;
- no borrowing across samples, strata or weaker label tiers;
- SNV and indel counts are reported separately, and indel selection is not
  enabled until its own pilot semantics are validated;
- if production-candidate membership is not joined, the artifact is called
  **input-evidence-stratified**, not candidate-matched.

After the evidence join, rank by ascending:

```text
sha256(sample_id|CHROM|POS|REF|ALT|dataset_v3_2_20261119)
```

and take at most the exact cap per sample/stratum. The full hexadecimal digest
is stored as `rank`. Eligible rows beyond the cap remain in the superset with
`selection_status=over_cap`; they are not biologically ambiguous.

Insufficient yield does not automatically authorize candidate generation or a
weaker label rule. Candidate generation supplies hypotheses, not Reference
labels. Any fallback must also provide eligible RefCall evidence or another
independently justified negative-label source.

## 5. Cache construction and split protection

The model checkout has no native `reference_negatives.tsv.gz` merge operation.
The handoff therefore requires either a versioned per-sample labelled-VCF merge
or an equivalent adapter into `parse_labeled_vcf`. Canonicalization, duplicate
handling and conflicting-label rejection must use that existing contract.

For the primary control-versus-supplement experiment:

- assign `split` using the existing cohort rule;
- only existing training chromosomes enter the new training subset;
- chr21/chr22 tuning caches and the physical chr1 cache remain unchanged;
- do not merge the whole superset indiscriminately into training, tuning and
  evaluation caches;
- build full features only for selected alleles and publish a new immutable,
  fingerprint-bound cache.

The physical chr1 split is Development under the model repository's ADRs, not
an untouched confirmation set. If enriched tuning/evaluation data is desired,
it must be a separately versioned dataset and both control and treatment must be
scored on that same population.

## 6. Output contract

Create a new root, for example:

```text
/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_dataset_v3_2_20261119/
```

Refuse to overwrite an existing non-empty final root. Publish atomically and
retain staging output separately for diagnosis on failure.

Required files:

| File | Content |
|---|---|
| `native_refcall_superset.tsv.gz` | All native-eligible rows, evidence fields and selection disposition |
| `reference_negatives.tsv.gz` | Selected training rows only, one row per canonical allele |
| `excluded_ambiguous.tsv.gz` | Stage-A and Stage-B exclusions with stage and explicit reason |
| `selection_policy.json` | Evidence namespaces, exact bands/caps, normal rule, hash salt and policy version |
| `hard_anchor_manifest.json` | Approved parquet pointer/hash, 58 sample IDs and zero-collision attestation |
| `summary.json` | Counts by stage, sample, stratum, variant type, split, normal tier and selection disposition |
| `provenance.json` | Commands, environments, code commits/hashes and input/output hashes |
| `handoff.json` | Consumer paths/hashes, schema/policy versions and experimental status |
| `README.md` | Method, counts, caveats, release status and downstream validation requirements |

Selected-row columns are fixed:

```text
sample_id CHROM POS REF ALT label label_semantics variant_type split
ds_alt ds_dp ds_vaf ds_gq ds_pl_ref ds_pl_het ds_pl_hom ds_gt ds_filter
native_reason native_stratum
precap_td_alt precap_td_dp precap_td_vaf precap_nd_alt precap_nd_dp
normal_vcf_state normal_evidence_tier
other_caller_alt callable stratum stratum_evidence rank
```

The superset additionally carries `selection_status` and `selection_reason`.
`reference_negatives.tsv.gz` has no `selected=0` rows. Every selected row has
`stratum_evidence=evosomatic_precap_v1`. `handoff.json` declares
`status=experimental_weak_label_supplement` and declares
`candidate_matched=false` unless production-candidate membership was actually
measured.

`summary.json` must reconcile native eligible, selected, over-cap and every
excluded disposition. Caps and sample shortfalls are explicit. All output files
are hash-bound; sorted text is bgzip-compressed, and tabix is required only for
a layout whose chromosome ordering supports it.

## 7. Execution order and validation

1. **Preflight:** verify all 58 samples, reserved/excluded exclusions, approved
   hashes, original and normalized DeepSomatic VCFs, native VCFs, indexes,
   BAMs, BED and FASTA. Verify original/native evidence joins without writing
   selected rows.
2. **One-sample dry-run:** build a temporary preview, validate schemas,
   original-caller joins, `precap` evidence and count reconciliation. Do not
   publish.
3. **Three-sample pilot:** process
   `PRJNA298330_3942,PRJNA298330_3812,PRJNA298376_4007`. Review native versus
   `precap` distributions, normal conflicts, variant types and eligible yields.
   Freeze `selection_policy.json` before continuing.
4. **Full run:** process all 58 train-pool samples under the frozen policy and
   publish atomically.

Full-run acceptance requires:

- exactly 58 train-pool samples and zero reserved/cohort-excluded samples;
- zero approved-anchor collisions and duplicate canonical keys;
- every selected row passes native eligibility and its declared `precap`
  stratum;
- no ALT0/ALT1 backfill into ALT2 strata and no `precap` ALT>=4 selection;
- no training-row admission from chr1/chr21/chr22 into the primary experiment;
- exact caps respected as maxima, with all shortfalls accounted;
- selected, over-cap and excluded counts reconcile with file row counts;
- original caller, native, BAM, BED, FASTA and approved-release hashes unchanged;
- deterministic output for identical inputs, code and frozen policy;
- indels either independently validated or absent with an explicit documented
  scope limitation.

Any failed precondition or validation stops execution. Do not silently relax a
rule to reach a cap.

## 8. Peer-review defense and scientific validation

A defensible methods statement is:

> We generated fixed Reference weak labels from native DeepSomatic RefCall
> candidates excluded by the original three-class gates, applied caller/normal
> ambiguity vetoes, and used deterministic EvoSomatic-input-evidence-stratified
> negative sampling.

The paper must also state:

- labels are workflow-derived and circularity is not solved;
- DeepSomatic RefCall is model evidence, not independent genotype truth;
- native and EvoSomatic ALT/DP/VAF are distinct evidence namespaces;
- ALT0 examples can be valid Reference examples but do not count toward ALT2
  coverage;
- `precap` is one declared EvoSomatic evidence view, not production-candidate
  membership or biological truth;
- the low-VAF/ALT2 recall trade-off is an operating-point choice, not a free
  precision gain;
- SEQC2 results used to design the strata are development evidence, not an
  untouched final test.

Scientific acceptance is downstream of dataset publication and requires a
same-recipe control retrain, ALT2 TP/FP reporting, ALT>=4 protection,
SNV/indel and normal-evidence-stratified results, and native-stratified versus
input-stratified ablation where the distinction is material. Accuracy-promotion
claims should follow the model repository's paired multi-seed contract; its
current context requires at least 10 samples by three seeds, a paired site-level
Somatic AP 95% confidence interval excluding zero, and the same direction in at
least two of three seeds. Confirmation requires data whose evaluation history
supports that role; historical chr1 and benchmark-informed SEQC2 results do not
meet that standard.

## 9. Strongest opposite view and retained decision

The strongest alternative is native-only v3: it is simpler, more general and
closer to the original native-label definition. ALT0 Reference examples can be
valid, and `precap` selection adds model-specific complexity without creating
independent truth. If native-only v3 performs well externally, it is preferable.

This revision therefore does not discard or relabel the native pool. It keeps
the reusable superset, permits a native-stratified ablation and uses `precap`
only for the declared EvoSomatic-specific selection. It does not assume that
the more complicated design wins. The measured two-of-three-sample mismatch in
Section 2.3 is sufficient to require the distinction before a full build, not
sufficient to claim a downstream accuracy improvement.

## 10. Release condition

This design is recorded for review and remains **held**. The only authorized
next execution, after an explicit operator release, is the one-sample dry-run
followed by the three-sample evidence pilot. The 58-sample full build requires
review and approval of the pilot and its frozen `selection_policy.json`.
Training, prediction and benchmark evaluation remain separate, held actions.
