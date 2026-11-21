# WES ALT2 false-positive reduction pilot

This design records the decisions from the v3.5 review. The objective is to
reduce false-positive somatic SNVs at the same recall in both DNA and DNA+RNA.
The five-sample diagnostic work comes first. Training and full-cohort work
require separate releases. The existing dataset contracts and screening rules
are in [v3.5](dataset-preparation-v3.5.md) and its
[v3.4 base specification](dataset-preparation-v3.4.md).

## Evidence for the intervention

- Round 4 called 14,107 DNA and 11,891 DNA+RNA false-positive SNVs with exactly
  two tumor ALT reads. Each arm also found 42 truth SNVs with two ALT reads.
  Requiring three reads would lose those hits. A score-only cutoff kept all
  baseline hits but removed only 2.0% and 2.6% of false positives, respectively.
  The Round 4 read-support summary pooled variant types. The SNV-only counts
  come from joining evaluator rows to final VCFs by exact allele.
  [Round 4 benchmark record](/t9k/mnt/hdd/work/Vax/candidate_vcf/docs/experiments/wes-cont58-s152131-2026-11-18/README.md)
- The training Reference pool is sparse in part of the two-ALT regime. That
  makes a coverage gap a plausible cause and motivates a controlled training
  comparison. The primary DP 20–39 band contains 38% and 31% of Round 4 SNV FPs
  in the DNA and DNA+RNA arms. The secondary band has to be assessed on its
  own, especially below DP 20.
  [v3.5 selection strata](dataset-preparation-v3.5.md#2-revised-selection-strata)
- The five-sample replay found 89,702 screened rows. The three samples with
  candidate streams have 3,859 exact candidate matches with agreement on two
  ALT reads. Only 214 are below DP 20, and sample 4007 supplies 2,957 of the
  matches. The other two samples have unmeasured candidate membership. These
  counts precede affirmative evidence review and planner simulation.
  [Five-sample replay](dataset-preparation-v3.5.md#screened-yield-and-candidate-overlap)

## Agreed pilot design

1. **Check feasibility in the five trial samples.** Count screened rows,
   exact production-candidate matches, admitted weak negatives, independently
   supported matched positives, and planned visits by tumor depth, sample,
   and project. Use v3.5's depth/VAF strata and proposed caps as planning
   inputs, then freeze exposure, caps and schedule from P0.2. If evidence or
   coverage is too sparse or concentrated for a useful comparison, hold
   training and extend evidence collection.
2. **Require evidence for labels.** A first-pilot weak negative needs
   affirmative evidence against the exact somatic allele, such as a
   reproducible alignment artifact or independent tumor evidence with
   sensitivity at the suspected VAF. Preserve the supporting evidence and
   audit unresolved candidates separately. Keep all benchmark alleles out of
   the training handoff when they come from held-out samples. Within the
   training cohort, anti-join known-positive allele identities from the
   negative view. Existing Somatic, Germline and Reference anchors retain
   their roles.
3. **Add one sample first if positives are scarce.** Prefer one additional
   training-eligible WES sample with independent evidence and a suitable
   assay/depth match. Verify patient and replicate separation and measure
   its incremental yield before further expansion. An external WES source
   is exploratory only and stays separate from the primary experiment and
   promotion decisions.
4. **Use matched controls.** Compare continuation on anchors,
   anchors plus audited negatives, and anchors plus the same negatives
   and independently supported low-ALT positives matched on depth and assay.
   Hold starting checkpoint, candidate and feature contracts, and optimizer
   schedule fixed within each comparison. Match realized negative exposure
   in the treatment arms. Include a frozen-model comparator fitted to score
   and read evidence on separate development data.
5. **Preserve recall and require a material FP reduction.** Define the ALT2
   truth group from frozen model-independent tumor evidence in a fixed
   scoring territory, including missed truth alleles. Lock operating points
   before scoring. A treatment must reduce ALT2 FPs versus its matched
   control with zero net loss of ALT2 and overall truth SNVs in each
   modality. The same training arm must then achieve at least 20% fewer
   ALT2 FPs than the strongest eligible frozen-model comparator in both
   modalities to justify scaling. Report paired gained and lost alleles.
6. **Qualify the runtime on fixed work.** Use the dedicated EvoSomatic
   worktree. Qualify the staged example-tree path against packed storage
   using actual Phase 3 batches and validate keys, order, and feature-array
   parity. Check compilation and variable-length legacy reads separately
   for numerical and decision parity. Time launch to exit, including
   staging, mining and evaluation. The current opt-in patches and reader
   checks are component evidence. The local A40 can run bounded checks and
   the t9k runner is an option after a job-specific dry run.
7. **Reserve independent confirmation.** Use HCC1395 WES for development
   and mechanism checks. Before independent scoring, freeze the panel,
   callable territory, decision rule, recall-preservation margin and
   analysis. Report indels and other protected strata separately. A pilot
   pass supports a decision to scale. Independent confirmation establishes
   how well the result transfers to new tumors and assays.

## Execution boundary

The remaining work is to bind and audit evidence sources (P0.3), measure
planner exposure (P0.2), verify the consumer merge (P0.4), and qualify the
runtime and evaluator on bounded work. The [specification](wes-alt2-pilot-spec.md)
defines the deliverables and acceptance conditions. The
[ticket index](tickets/README.md) records dependencies and the two-repository
handoff. The five-sample replay and the remote server dry run are complete.
No pilot training, independent scoring or 58-sample build has been released
by this design.
