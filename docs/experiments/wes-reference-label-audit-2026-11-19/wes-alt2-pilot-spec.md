# Specification for the WES ALT2 false-positive reduction pilot

Status: implementation handoff for the bounded pilot. The
[design record](wes-alt2-pilot-design.md) explains the decisions, and the
[ticket index](tickets/README.md) describes the implementation order.

## Problem statement

Two-ALT SNVs dominate the full WES benchmark's false positives. Global score
and ALT-read cutoffs recover little precision at the existing recall or discard
real low-support variants. The training-label audit found a plausible
negative-example coverage gap. The pilot needs to establish whether filling
that gap improves discrimination and whether matched positives protect recall.

## Solution

Build and audit a small, reproducible training supplement. Compare the approved
matched-step arms and a frozen-model comparator on the same eligible
population. Use an exact-allele evidence contract and a predeclared recall
gate, with the 20% FP reduction criterion as the decision about scaling.
Qualify storage and model speedups against equivalent work before use.

## User stories

1. As a label curator, I want to replay the five-sample screen and candidate
   join so that I can quantify coverage by depth and project.
2. As a label curator, I want missing candidate streams and unresolved evidence
   to stay visible so that missing observations cannot become negative labels.
3. As a label curator, I want the evidence for each admitted negative and
   independently supported matched positive so that I can audit the labels.
4. As a study lead, I want an incremental sixth-sample option so that I can
   address a shortfall while keeping patient and replicate splits intact.
5. As a study lead, I want external WES results isolated so that exploratory
   evidence cannot affect the primary or confirmation decision.
6. As a training operator, I want planner exposure and a consumer dry run so
   that I can detect imbalances, collisions and incompatible features before
   training.
7. As a training operator, I want matched-step arms with matched negative
   exposure so that I can distinguish the effects of negatives, positives,
   and continued optimization.
8. As a runtime operator, I want parity and elapsed-time evidence on actual
   batches so that I can use a faster backend without changing the experiment.
9. As a benchmark operator, I want a fixed ALT2 truth denominator that
   includes missed alleles so that callers cannot change the recall target.
10. As a benchmark operator, I want a frozen-model comparator fitted on
    separate development data so that I can measure the incremental value of
    retraining.
11. As a study lead, I want paired allele gains and losses and separate
    DNA and DNA+RNA results so that I can enforce the recall and scaling gates.
12. As a reviewer, I want the independent confirmation design frozen before
    scoring so that its conclusions are distinguishable from development.

## Implementation decisions

### Dataset and admission

- Retain the v3.5 SNV-only screening policy, chr2–chr20 train split, v3.4
  canonical identity and release namespaces. Use
  `(sample_id, CHROM, POS, REF, ALT)` with 1-based VCF POS externally and
  convert at the EvoSomatic consumer boundary. Check reference and sample
  identity before joining. Report screen eligibility, candidate membership
  and admission as distinct fields. Report unknown candidate membership
  separately from exact matches and known misses.
- Reconcile the screening replay to the published five-sample counts. Match
  tumor ALT counts across the candidate and `precap` namespaces where both
  exist and report discordance. Stratify depth at ≤16, 17–19, 20–39, and ≥40,
  retaining the v3.5 VAF and depth criteria for the primary stratum.
- For every admitted weak negative, preserve the exact allele, evidence
  source, observation or detection limit, and disposition. Accept
  reproducible artifact evidence or independent tumor evidence sensitive
  enough for the suspected VAF under the frozen diagnostic policy. Record
  unresolved rows for the audit. Treat the released label as workflow-derived
  weak Reference. Keep the normal-uninformative view separate.
- Bind independent support for low-ALT positives and the assay/depth match.
  Audit selected candidates and near misses using documented sampling
  probabilities. Screen against known positives and existing anchors with
  exact sample-allele joins. Verify no forbidden split or patient/replicate
  overlap. If the five-sample positive yield is insufficient, consider one
  additional eligible WES sample first and record its incremental coverage.
  Any external WES fallback is exploratory and cannot count toward a primary
  gate.

### Handoff and runtime

- Use the pinned recipe to estimate supplement visits, Somatic revisits,
  optimizer steps and exposure by project, sample and stratum. Label
  mining projections as simulations and count realized visits from logs
  after training. Freeze the feasibility criteria and exposure before
  consuming the pilot outputs. Record the chosen cap policy and unresolved
  depth or project gaps.
- Exercise the real EvoSomatic label parser and cache consumer on a
  diagnostic slice. Confirm stable-key uniqueness, unchanged anchors and
  feature parity, and retained weak-label provenance through the handoff.
  Bind inputs, policy, implementation, schema, checkpoint and environment
  to a receipt with row counts and hashes. Use new output roots and validate
  artifacts before publication.
- Qualify the opt-in staged example-tree reader using a fixed production
  sampler plan. Verify source/catalog identity, identical keys, order and
  tensors, and an explicit packed path for unsupported features. Measure
  launch-to-exit runtime with stage attribution. For the legacy model,
  qualify compilation and variable-length reads separately under a
  prespecified numerical and decision-parity rule. Use the same qualified
  settings across matched arms. Use the packed runtime when an optional
  acceleration fails qualification. Use bounded local checks or a
  job-specific t9k quota and server dry run before remote submission.

### Study protocol and scoring

- Compare anchors-only continuation, anchors plus audited negatives, and the
  same negative exposure plus independently supported matched positives.
  Freeze the checkpoint, within-modality candidate and feature contracts,
  optimization schedule, steps, seed policy, and arm definitions.
- Fit the frozen score-plus-read-evidence rule on separately declared
  development data. Select and freeze the strongest eligible rule on
  development data before pilot scoring. Use the same territory, matching,
  truth universe, and published comparison rules across arms. A pilot
  comparator that fails the agreed recall requirements cannot support a
  scaling decision.
- Bind eligible truth SNVs and ALT2 status to model-independent tumor
  evidence over the declared callable evaluation territory. Include truth
  SNVs missed by any model. Assign ALT2 strata to query FPs using the frozen
  evidence definition as well. Record truth denominator, TP/FP/FN, exact
  gained and lost truth alleles, and FP burden per callable megabase for DNA
  and DNA+RNA separately. Report indels and other protected strata separately.
- For each modality, a treatment must reduce ALT2 FPs relative to its
  matched control, with ALT2 TP and overall SNV TP at least as high as the
  control. For scaling, the same treatment must also reduce ALT2 FP by
  at least 20% relative to the strongest eligible frozen comparator in
  each modality. Report absolute differences and relative reduction.
  Missing eligible comparator measurements yield an inconclusive scaling
  decision. Zero comparator FPs offer no incremental reduction in that
  modality.
- Hold training if feasibility fails. After a successful pilot, require a
  separate release for full-cohort building, merging or training. Treat
  HCC1395 WES as development evidence. Lock the independent confirmation
  design, including the recall margin informed by eligible truth counts,
  before scoring independent subjects and assay conditions.

## Testing decisions

- Test at the diagnostic report, real consumer dry run, Phase 3 runtime
  qualification, and final-VCF evaluation boundaries. Reuse the existing
  five-sample replay, two-shard parity check, planner inputs and official
  Round 4 evaluator outputs as prior art. Use bounded real slices where
  available.
- Exercise exact-ALT matching, missing candidate streams, mismatched evidence
  namespaces, refused weak labels, positive/anchor collisions, and split
  leakage. Verify train-input counts and hashes and check anchors with the
  actual parser, cache writer, and cache reader.
- Verify matched batch identity and feature parity, unsupported-feature
  behavior, and frozen-decision parity for opt-in speedups. Keep staging and
  startup in the timing results.
- Exercise the decision report with missed ALT2 truths, equal TP counts with
  paired gains/losses, a recall failure in just one modality, the exact 20%
  boundary, a zero-FP comparator, an absent eligible comparator, and different
  arms winning each modality. Reconcile normalized query and truth counts
  and preserve the locked score inputs.

## Out of scope

- Changes to the production candidate policy, anchor labels, or existing
  release artifacts, and candidate generation across all 58 training samples.
- Indel-specific relabeling, architectural redesign, new backends beyond the
  existing optimization handoff, and use of benchmark labels for training.
- Execution of the full-cohort build, independent confirmation scoring,
  production integration, or publication of results under this pilot spec.

## Further notes

Record unresolved evidence, minimum useful pilot exposure, sample weighting,
exact optimizer schedule, and any independent confirmation power limits as
preflight or release decisions supported by the preceding measurements. A
bounded pilot release applies to its approved inputs and budget. It does not
release the existing full-build, merge, or training gates.
