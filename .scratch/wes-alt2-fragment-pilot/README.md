# WES ALT2 follow-up

The [v3.5 cohort dataset plan](../../docs/experiments/wes-reference-label-audit-2026-11-19/dataset-preparation-v3.5.md) is the active training-study design. This follow-up records diagnostics and bounded engineering. [Current v3.5 status](/t9k/mnt/.codex/artifacts/wes-alt2/v35-p02-balance-dod1ejry/v35-status.md).

The [design review](design.md) and [spec](spec.md) cover the fixed-candidate fragment comparison and the unresolved inputs to the matched training pilot. The [evidence and results](/t9k/mnt/.codex/artifacts/wes-alt2/followup-20261121.kBuqHI/followup-results.md) are recorded separately from source code and released labels.

| Ticket | Current state |
| --- | --- |
| [01 Fixed-call overlap replay](issues/01-fixed-candidate-ablations.md) | Implemented and replayed on archived Round 4. The tested cutoff fails aggregate SNV recall in both modalities. |
| [02 Label review packet](issues/02-label-evidence-readiness.md) | Implemented and replayed for the two available source pairs. Awaiting specimen linkage and independent exact-allele adjudication. |
| [03 Independent calibration](issues/03-independent-calibration-readiness.md) | [Source dossier](calibration-sources.md) complete. The candidate with the strongest data design requires institutional access and verification of callable DNA truth. |
| [04 Matched pilot](issues/04-run-the-matched-pilot.md) | Formal preflight remains held. Training checks use the EvoSomatic optimization checkout. |
| [05 Matched-normal ALT diagnostic](issues/05-measure-matched-normal-alt.md) | Implemented and replayed. The supplied GIAB bundle supports same-reference technical replication and HG008 WGS/RNA exploration. The independent primary WES calibration input is still unavailable. |
| [06 Exact-site template review](issues/06-review-fragment-evidence.md) | Implemented and verified against the real 23-site queue. Seven positive leads and one recurring mapping-quality lead remain in review. |
| [07 Alternative engineering qualification](issues/07-engineering-qualification.md) | Qualified on the A40 for the exact existing-label workload and checkpoint restart. The live pilot gate rejects this separate receipt. |
| [08 Existing-label weighting ablation](issues/08-match-existing-label-loss.md) | Completed on the A40. Both arms produced the same probe calls and had zero FP against workflow labels. The Round 4 archive audit verified a retrospective FP challenge frame. |
| [09 Additional SEQC2 normal library](issues/09-replay-seqc2-normal-coverage.md) | [Replay passed](/t9k/mnt/.codex/artifacts/wes-alt2/normal-coverage-replay-QN8Cu2ov/normal-coverage-results.md). IL fallback removed 296 DNA and 307 DNA+RNA corrected-ALT2 FPs versus the original archive, with every TP retained. |
| [10 Archived model parity probe](issues/10-check-round4-model-parity.md) | Passed on 40 original-batch occurrences with the Herdr optimization checkout. Full-callset parity remains open for any model-only contrast. |
| [11 Native IL baseline](issues/11-freeze-and-score-native-il.md) | The published checkpoint scored all 1,605 native candidates on the frozen panel and exported a verified VCF. |
| [12 Native IL single-normal replay](issues/12-evaluate-native-il-single-normal.md) | [Exploratory replay passed](/t9k/mnt/.codex/artifacts/wes-alt2/native-il-round4-RBlSTlYJ/native-il-results.md). One panel FP removed and all 885 detected truth SNVs retained. |
| [13 Matched WES residual review](issues/13-review-native-il-residual-mechanisms.md) | Complete. All 13 higher-support residuals lacked assessable dual alternate WES tumor coverage. |
| [14 WGS coverage sensitivity](issues/14-check-wgs-coverage-sensitivity.md) | [Complete](/t9k/mnt/.codex/artifacts/wes-alt2/native-il-residual-JMI6a6MP/residual-mechanism-results.md). WGS normal support was observed at 10 of 13 higher-support residuals and none of 26 matched truth controls. |
| [15 Normal-depth intervention](issues/15-replay-matched-normal-depth.md) | [Complete](/t9k/mnt/.codex/artifacts/wes-alt2/normal-depth-intervention-20261121/normal-depth-results.md). Full substitution removed eight primary residuals and lost three true calls. The post-hoc evidence-gated contrast motivates held-out evaluation. |

The study can reopen when the evidence audit admits enough labels and the independent calibration inputs, workload qualification, and exact G3 release are ready. The published HCC1395 development calls and newly verified public UHRR references are available for diagnostic work under their respective scopes.
