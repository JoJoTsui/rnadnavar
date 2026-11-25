# WES ALT2 pilot implementation tickets

Use these local tickets with the [pilot spec](../wes-alt2-pilot-spec.md) and
[design record](../wes-alt2-pilot-design.md). The initial frontier was 01, 04, and 05. All seven original tickets are integrated. Ticket 08 adds a split-aware balance audit.
Ticket dependencies describe implementation readiness. The dataset,
runtime and benchmark releases determine when an implemented command may
execute on the study inputs.

| Ticket | Blocked by | Repository and deliverable |
|---|---|---|
| [01 Replay the feasibility inventory](01-replay-feasibility-inventory.md) | None | rnadnavar. Reproducible five-sample inventory and exact candidate overlap. |
| [02 Publish the pilot evidence audit](02-publish-pilot-evidence-audit.md) | 01 | rnadnavar. Audited views, matched positives and a decision about whether to consider a sixth sample. |
| [03 Verify the training data handoff](03-verify-training-data-handoff.md) | 02 | rnadnavar and EvoSomatic_Continuous. A consumer dry run, planner exposure and a feasibility decision. |
| [04 Build the frozen WES scoring gate](04-build-frozen-wes-scoring-gate.md) | None | candidate_vcf. Fixed truth strata, frozen comparator and paired recall/FP reports. |
| [05 Qualify the pilot runtime](05-qualify-pilot-runtime.md) | None | EvoSomatic_Continuous. A bounded parity and timing receipt, with a packed fallback. |
| [06 Deliver the matched pilot comparison](06-deliver-matched-pilot-comparison.md) | 03, 04, 05 | EvoSomatic_Continuous and candidate_vcf. Locked arm definitions, realized exposure and a scaling verdict after release. |
| [07 Record the independent confirmation protocol](07-record-confirmation-protocol.md) | 06 | rnadnavar and candidate_vcf. Preregistered confirmation design after a passing pilot. |
| [08 Reconcile v3.5 sample balance](08-reconcile-v35-p02-balance.md) | 01, 02 | rnadnavar. [Complete capacity audit](/t9k/mnt/.codex/artifacts/wes-alt2/v35-p02-balance-dod1ejry/v35-status.md). Actual P0.2–P0.4 execution remains open. |
| [09 Screen a sixth v3.5 sample](09-screen-sixth-v35-sample.md) | 08 | rnadnavar. [Complete sixth-sample screen](/t9k/mnt/.codex/artifacts/wes-alt2/v35-sixth-screen-VBhfa6GA/sixth-screen-results.md). |
| [10 Audit v3.5 template support](10-audit-v35-template-support.md) | 09 | rnadnavar. [Complete template and matched-positive audit](/t9k/mnt/.codex/artifacts/wes-alt2/v35-mechanism-IHMzxYV6/mechanism-results.md). |
| [11 Replay fixed WES evidence](11-replay-v35-fixed-evidence.md) | 10 | candidate_vcf and rnadnavar. [Completed native-normal and overlap comparison](/t9k/mnt/.codex/artifacts/wes-alt2/v35-fixed-evidence-oEAvaq9o/fixed-evidence-results.md). |
| [12 Train exploratory evidence heads](12-train-exploratory-evidence-heads.md) | 11 | rnadnavar. [Completed fixed-cohort training and retrospective replay](/t9k/mnt/.codex/artifacts/wes-alt2/v35-evidence-heads-RYK2o3Hc/exploratory-training-results.md). |
| [13 Replay the frozen head on SEQC2 FD](13-replay-frozen-head-on-seqc2-fd.md) | 12 | rnadnavar. [Completed two-mode native FD technical transfer](/t9k/mnt/.codex/artifacts/wes-alt2/v35-seqc2-fd-SZNFCgg9/seqc2-fd-results.md). |
| [14 Run full native SEQC2 FD](14-run-full-seqc2-fd-benchmark.md) | 13 | Complete. [Full-territory evaluation](/t9k/mnt/joey/SHELL/.codex/artifacts/wes-alt2/v35-seqc2-fd-full-local-apaAJ8WA/evaluation/report.json). |
| [15 Audit full FD residuals](15-audit-full-fd-alt2-residuals.md) | 14 | Complete. [Normal and tumor read evidence](../v3.5-seqc2-fd-residual-results.md). |
| [16 Measure cross-library FD tumor recurrence](16-measure-cross-library-fd-tumor-recurrence.md) | 15 | Complete. [Pilot decision and release implications](../v3.5-fd-pilot-decision.md). |
| [17 Compare WES context on fixed FD calls](17-compare-wes-context-on-fixed-fd-calls.md) | 16 | Complete. [Fixed comparison and next pilot decision](../v3.5-fd-wes-context-results.md). |
| [18 Freeze LL score and replay IL and FD](18-freeze-ll-score-and-replay-il-fd.md) | 17 | Complete. [Replay and recall diagnosis](../v3.5-ll-score-replay-results.md). |
| [19 Trace FD model inputs](19-trace-fd-low-support-model-input.md) | 18 | Complete. [Template trace and training preflight](../v3.5-fd-input-trace-results.md). |
| [20 Measure cohort low-support positives](20-measure-cohort-low-support-workflow-positives.md) | 19 | Complete. [Exact support and matched evidence](../v3.5-cohort-low-support-results.md). |
| [21 Expand strict dual-ALT2 matching](21-expand-dual-alt2-cohort-matching.md) | 20 | Complete. [Evidence and study decision](../v3.5-dual-alt2-expanded-results.md). |
| [22 Compare original DeepSomatic and the EvoSomatic cache](22-compare-original-deepsomatic-with-cohort-cache.md) | 21 | Complete. [Exact lineage and raw emission audit](../v3.5-deepsomatic-comparison-results.md). |
| [23 Trace fixed candidates through both encoders](23-trace-fixed-candidate-encoders.md) | 22 | Complete for 22 alleles. [Encoder feasibility and scoring gate](../v3.5-fixed-candidate-encoder-results.md). |
| [24 Verify donor and contig exposure](24-verify-donor-and-contig-exposure.md) | 22 | Complete for the frozen checkpoint. Donor 3812 had realized training exposure. |
| [25 Use completed DeepSomatic LL and IL](25-reuse-completed-deepsomatic-ll-il.md) | 22 | LL/IL exact truth join complete. Cache control and omitted candidate review ready. |
| [26 Match omitted controls to ALT2 positives](26-match-omitted-workflow-controls.md) | 25 | Complete. [Pairing and model-input results](../v3.5-omitted-control-results.md). |
| [27 Screen omitted hard controls](27-screen-omitted-hard-controls.md) | 26 | Complete. [Frozen score and review](../v3.5-hard-omission-review-results.md). |
| [28 Compare approved-cache Reference exposure](28-run-approved-cache-exposure-pilot.md) | 27 | Complete. [Paired LL and IL results](../v3.5-approved-exposure-results.md). |
| [29 Replay paired native WES scores](29-replay-paired-native-wes-scores.md) | 23, 24, 28 | Complete. [Protected recall and proxy results](../v3.5-paired-scoring-results.md). |
| [30 Test template concordance and normal evidence](30-test-template-normal-concordance.md) | 29 | Complete. [Exploratory recall and opportunity results](../v3.5-template-normal-results.md). |
| [31 Prepare the hard-negative review packet](31-prepare-hard-negative-review-packet.md) | Source comparison | Complete. [Wider workflow sample and review queue](../v3.5-supplement-review-results.md). |
| [32 Match six hard omissions to weak Somatic controls](32-match-hard-omissions-to-weak-somatic-controls.md) | 31 | Complete. [Matching and evidence review](../v3.5-hard-control-match-results.md). |
| [33 Measure within-library weak-positive opportunity](33-measure-within-library-weak-positive-opportunity.md) | 32 | Complete. [Read recount, opportunity and decision](../v3.5-library-thinning-results.md). |
| [34 Run the frozen within-library recall stress test](34-run-within-library-frozen-recall-stress.md) | 33 | Complete. [Frozen scores and paired decision](../v3.5-within-library-recall-stress-results.md). |
| [35 Replay approved-cache exposure on the frozen recall panel](35-replay-approved-exposure-on-frozen-recall-panel.md) | 28, 34 | Complete. [Paired recall and FP-proxy results](../v3.5-approved-exposure-recall-results.md). |
| [36 Scout omitted Germline controls](36-scout-omitted-germline-controls.md) | 35 | Complete. [Evidence and frozen scores](../v3.5-germline-omission-scout-results.md). |
| [37 Scout the workflow-first Germline depth band](37-scout-workflow-first-germline-depth.md) | 36 | Complete. [Source-first evidence and score result](../v3.5-workflow-depth-germline-scout-results.md). |
| [38 Audit competing placements for hard-omission reads](38-audit-hard-omission-read-placement.md) | 32, 34, 37 | Complete. [Placement and mate evidence](../v3.5-hard-omission-placement-results.md). |
| [39 Run SEQC2 same-library no-change controls](39-run-seqc2-normal-no-change-control.md) | 34, 38 | Complete. [Frozen role swaps and branch probe](../v3.5-normal-no-change-results.md). |
| [40 Audit candidate-statistics reliance on unchanged archives](40-audit-candidate-statistics-on-unchanged-archives.md) | 39 | Complete. [Paired archived recall and proxy outcomes](../v3.5-candidate-statistics-archive-audit-results.md). |
| [41 Trace candidate and encoded read provenance](41-trace-candidate-and-encoded-read-provenance.md) | 40 | Complete. [Trace and fixed-weight probe](../v3.5-candidate-read-provenance-results.md). |
| [42 Close exact archive coverage on the frozen omission frame](42-close-omission-archive-coverage.md) | 22, 31 | Complete. [Coverage and truth controls](../v3.5-omission-archive-coverage-results.md). |
| [43 Compare cross-library and same-library SEQC2 controls](43-compare-cross-library-normal-controls.md) | 39, 42 | Complete. [Paired technical outcomes](../v3.5-cross-library-control-results.md). |
| [44 Audit model support and label overlap before scoring](44-audit-support-and-label-overlap-before-scoring.md) | 32, 41, 43 | Complete. [Pre-scoring feasibility](../v3.5-pre-scoring-feasibility-results.md). |
| [45 Audit ALT fragment families and molecular tag availability](45-audit-alt-fragment-family-evidence.md) | 38, 44 | Complete. [Molecular evidence and recall counterexamples](../v3.5-molecular-support-results.md). |
| [46 Bind unresolved omissions to a review-only dataset handoff](46-bind-unresolved-omissions-to-dataset-exclusion.md) | 44, 45 | Complete. [Exact label and cache exclusion](../v3.5-review-only-handoff-results.md). |
| [47 Audit approved shallow exposure capacity](47-audit-approved-shallow-exposure-capacity.md) | 21, 28, 44, 46 | Complete. [Native and loader preflight](../v3.5-approved-shallow-exposure-preflight-results.md). |
| [48 Expand approved positive anchors](48-expand-approved-positive-anchors.md) | 21, 44, 47 | Complete. [Depth census and native reconciliation](../v3.5-approved-anchor-expansion-results.md). |
| [49 Test whole-template thinning on three approved anchors](49-test-approved-whole-template-thinning.md) | 34, 47, 48 | Complete. [Matched technical outcomes](../v3.5-cohort-template-thinning-results.md). |
| [50 Freeze baseline-stratified retention](50-freeze-baseline-stratified-retention.md) | 34, 48, 49 | Complete. [Paired retention and recovery outcomes](../v3.5-baseline-stratified-retention-results.md). |
| [51 Test encoder-aware ALT-template selection](51-test-encoder-aware-alt-template-draws.md) | 41, 49, 50 | Complete. [Technical support and paired scores](../v3.5-encoder-aware-thinning-results.md). |
| [52 Compare depth-only and ALT attenuation](52-compare-depth-and-alt-attenuation.md) | 34, 50, 51 | Complete. [Four matched pairs and recall decisions](../v3.5-matched-depth-alt-attenuation-results.md). |
| [53 Audit cross-chromosome exposure](53-audit-cross-chromosome-exposure.md) | 48, 52 | Complete. [Natural overlap and decision](../v3.5-cross-chromosome-exposure-results.md). |
| [54 Test broader-depth transfer feasibility](54-test-broader-depth-transfer-feasibility.md) | 52, 53 | Complete. [Transfer preflight and decision](../v3.5-broader-depth-transfer-results.md). |
| [55 Audit RNA conflict at a transfer control](55-audit-rna-conflict-at-transfer-control.md) | 54 | Complete. [Read and label provenance](../v3.5-rna-allele-conflict-results.md). |
| [56 Census RNA mate disagreement](56-census-rna-mate-disagreement.md) | 54, 55 | Complete. [Within-library recurrence](../v3.5-rna-mate-discordance-census-results.md). |
| [57 Audit cross-library RNA recurrence](57-audit-cross-library-rna-recurrence.md) | 56 | Complete. [Cross-library evidence and positive-control gap](../v3.5-rna-cross-library-replication-results.md). |
| [58 Audit natural SEQC2 RNA recall](58-audit-seqc2-natural-rna-recall.md) | 52, 57 | Complete. [Frozen two-site retention panel](../v3.5-seqc2-rna-recall-opportunity-results.md). |
| [59 Package trainable approved ALT2 supplement](59-package-approved-alt2-supplement.md) | 53, 58 | Complete. [Dataset and loader handoff](../v3.5-approved-alt2-supplement-results.md). |
| [60 Verify novel omission evidence](60-census-novel-omission-evidence.md) | 59 | Complete. [Multi-donor diagnostic and training decision](../v3.5-novel-omission-census-results.md). |
| [61 Trace distinct-template residual errors](61-distinct-template-residual-diagnostic.md) | 60 | Complete. [100-row model-test manifest and decision](../v3.5-distinct-template-omission-results.md). |
| [62 Test fragment-aware inputs](62-fragment-representation-paired-test.md) | 61 | Complete. [Paired model-test results](../v3.5-fragment-representation-results.md). |
| [63 Fit the additive fragment adapter](63-additive-fragment-adapter.md) | 62 | Complete. [Matched fit, benchmark, and decision](../v3.5-additive-fragment-adapter-results.md). |
| [64 Search approved hard fragments](64-approved-hard-fragment-search.md) | 63 | Complete. [Broader label evidence and model-test packet](../v3.5-approved-hard-fragment-search-results.md). |
| [65 Test auxiliary fragment reliability](65-aux-fragment-reliability.md) | 64 | Complete. [Technical fit and held testing](../v3.5-aux-fragment-reliability-results.md). |
| [66 Add exact fragment encoder inputs](66-exact-fragment-encoder.md) | 65 | Complete. [Paired replay and multi-sample handoff](../v3.5-exact-fragment-encoder-results.md). |
| [67 Test batches across donors](67-fragment-multisample.md) | 66 | Complete. [Mixed-donor receipt and training boundary](../v3.5-fragment-multisample-results.md). |
| [68 Mask unlabeled supervision](68-mask-supplement-supervision.md) | 67 | Complete. [Native gradient checks and training boundary](../v3.5-masked-supervision-results.md). |
| [69 Verify optimizer-window parity](69-supplement-optimizer-parity.md) | 68 | Complete. [Native output and AdamW parity](../v3.5-supplement-optimizer-results.md). |
| [70 Audit LL and IL protected retention](70-paired-retention-gate.md) | 69 | Complete. [Paired assessment](../v3.5-paired-retention-gate-results.md). |
| [71 Check technical transfer across donors](71-technical-donor-transfer.md) | 70 | Complete. [Donor folds and launch record](../v3.5-technical-donor-transfer-results.md). |
| [72 Package weak Reference controls](72-weak-reference-control-pilot.md) | 61, 71 | Complete. [Weak targets and model smoke](../v3.5-weak-reference-pilot-results.md). |
| [73 Expand the cohort ALT2 model-test set](73-expand-distinct-template-test.md) | 61, 67, 72 | Complete. [249-row model-test handoff](../v3.5-distinct-template-expansion-results.md). |
| [74 Qualify cohort model disagreements](74-hard-disagreement-qualification.md) | 72, 73 | Complete. [74 model-test packets and admission outcomes](../v3.5-hard-disagreement-qualification-results.md). |
| [75 Recheck priority indexes and normals](75-distinct-fragment-provenance.md) | 74 | Complete. [Index-rechecked priority handoff](../v3.5-distinct-fragment-provenance-results.md). |
| [76 Publish the exploratory supplement](76-release-exploratory-supplement.md) | 72–75 | Complete. [Consolidated model-test release](../v3.5-exploratory-release-results.md). |
| [77 Audit Germline disagreements](77-audit-germline-disagreements.md) | 74, 76 | Complete. [Separate normal-support audit](../v3.5-germline-disagreement-audit-results.md). |
| [78 Test normal-depth sensitivity](78-germline-normal-depth-perturbation.md) | 77 | Complete. [Paired normal-read perturbation](../v3.5-germline-normal-thinning-results.md). |
| [79 Test bounded normal evidence](79-normal-evidence-intervention.md) | 78 | Complete. [Technical benefit and protected exposure](../v3.5-normal-evidence-intervention-results.md). |

## Implementation handoff

Use the [dedicated EvoSomatic worktree](/t9k/mnt/.codex/worktrees/evosomatic-wes-alt2)
as the source of the existing opt-in payload and compute changes. Those changes
are currently uncommitted. Review and preserve them before basing any further
work on that checkout. Keep code in its owning repository and bind each
repository's revision and any temporary source diff in the implementation
handoff. Use artifact receipts for cross-repository dependencies. The
candidate_vcf evaluator owns final-VCF scoring.

The pilot follows the v3.4/v3.5 release boundaries. A successful five-sample
handoff can support a separately released bounded pilot. Full-cohort
execution and independent confirmation scoring are outside these tickets.

## Local integration branches

Implementation is on `integrate/wes-alt2-pilot` in each owning repository:

| Checkout | Integration checkpoints |
|---|---|
| [rnadnavar](/t9k/mnt/.codex/worktrees/wes-alt2-rnadnavar) | Inventory `7720ab4`, evidence audit `e8f53bc`, reserved-identity and near-miss review `4f41c8f`, confirmation protocol `dc01f15` |
| [candidate_vcf](/t9k/mnt/.codex/worktrees/wes-alt2-candidate-vcf) | Frozen scorer `f577e597`, biological split and comparator provenance `908dcf7` |
| [EvoSomatic_Continuous](/t9k/mnt/.codex/worktrees/wes-alt2-evosomatic) | Runtime `77d5f8a`, consumer and sampler handoff `f95ceea`, staged content binding `5274b87`, matched study `ec91735` (integration `1a4562f`) |

The five-sample diagnostic admits zero labels while review is pending. The
[consumer handoff receipt](/t9k/mnt/.codex/worktrees/wes-alt2-evosomatic/records/wes-alt2-handoff-20261121/receipt.json)
records the hold. The
[runtime receipt](/t9k/mnt/.codex/worktrees/wes-alt2-evosomatic/records/wes-alt2-phase3-runtime-20261121.json)
keeps the packed fallback pending target workload qualification. Round 4
replay reconciles the archived SNV scorer output. The real ALT2 evidence
universe and disjoint comparator data are inputs to a future released run.

The [study runner](/t9k/mnt/.codex/worktrees/wes-alt2-evosomatic/docs/optimization/wes-alt2-study.md)
can freeze a packet and authenticate released training and scoring results.
The [confirmation recorder](../wes-alt2-confirmation-cli.md) consumes its
decision without launching scoring. The current
[confirmation record](../confirmation-2026-11-21/confirmation.md) is held.

Ticket 80 is complete. The [protected SEQC2 recall check](../v3.5-normal-evidence-protected-exposure-results.md) found six protected Somatic-to-Germline flips in the stress views. Keep the locked branch out of the model-testing path.

Ticket 81 is complete. The [weak Reference final-layer ablation](../v3.5-weak-reference-ablation-results.md) changed zero exploratory cohort calls and retained every baseline Somatic call in the protected panel.

Ticket 82 is complete. The [normal-null replay](../v3.5-normal-null-pilot-results.md) published 126 native test features and admitted zero training targets.

Ticket 83 is complete. The [shallow-normal Germline supplement](../v3.5-shallow-germline-supplement-results.md) includes 141 opt-in weak views. All three trial heads failed the frozen protected recall gate.

Ticket 84 is complete. The [balanced shallow-normal pilot](../v3.5-balanced-shallow-normal-results.md) published 142 positive controls. The fitted heads failed the protected recall gate.

Ticket 85 is complete. The [shared support audit](../v3.5-shared-shallow-support-results.md) released 18 verified retained-ALT Germline views for model testing.

Ticket 86 is complete. The [retained-ALT donor expansion](../v3.5-retained-alt-donor-expansion-results.md) released 39 verified test views and covers all three held folds across distinct tumor support cells.

Ticket 87 is complete. The [low-support model-test panel](../v3.5-low-tumor-support-overlap-results.md) covers five donors and all three held folds in the same low-tumor-support cell.

Ticket 88 is complete. The [symmetric training bank](../v3.5-symmetric-training-bank-results.md) released 31 exact weak-label pairs across four donors for opt-in use.

Ticket 89 is complete. The [symmetric paired fit](../v3.5-symmetric-donor-fit-results.md) reduced held Germline miscalls but failed one protected stress observation.

Ticket 90 is complete. The [native fragment-input pilot](../v3.5-native-fragment-input-pilot-results.md) released verified sidecars and kept the frozen model after the paired protection failure.

Ticket 91 is complete. The [geometry contrast bank](../v3.5-native-geometry-contrast-results.md) released 278 model-test views and a matched 128-view opt-in weak-label subset.

Ticket 92 is complete. The [matched geometry fit](../v3.5-matched-geometry-projection-fit-results.md) left held calls unchanged and kept the frozen checkpoint after a protected stress loss.

Ticket 93 is complete. The [split-normal replay](../v3.5-normal-split-controls-results.md) released 378 views across five donors and found zero controls in the strict RefCall ALT2 support stratum.

Ticket 94 is complete. The [complementary-label pilot](../v3.5-complementary-normal-fit-results.md) released opt-in controls across four donors, reproduced the technical gains after isolating support screening, and retained the frozen checkpoint after the protected stress failure.

Ticket 95 is complete. The [non-held strict RefCall audit](../v3.5-nonheld-strict-refcall-results.md) released 90 model-test features and 22 opt-in easy weak Reference controls following scratch index replay.

Ticket 96 is complete. The [workflow-first expansion](../v3.5-refcall-workflow-expansion-results.md) scored 768 candidates from six donors and released 106 strict features for model tests. The archive and read-evidence gates admitted zero training labels.

Ticket 97 is complete. The [native single-fragment benchmark](../v3.5-native-molecule-benchmark-results.md) found a large LL proxy stratum with supported truth overlap. The six-donor cohort packet remains available for model testing.

Ticket 98 is complete. The [support-matched Somatic control views](../v3.5-single-fragment-positive-controls-results.md) add 148 reloaded model-test views across three aliquots and leave the strict hard negatives unresolved.

Ticket 99 is complete. The [paired placement audit](../v3.5-paired-alt-placement-results.md) recovered assay coverage on aligned segments without a paired relocation lead or a training label.
