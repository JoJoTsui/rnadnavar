# Obsolete documentation archive

Status: archive for back-tracing only. Nothing here is current guidance.
Archived: 2026-12-08. Files were moved with `git mv`, so history is intact and
any document can be restored with `git mv docs/obsolete/<path> docs/<path>`.

Scope: dataset and labelling documents (main callset + supplementary callset).
Pipeline feature guides (`usage.md`, `output.md`, `HYBRID_*`, MAF/RNA-editing/
VCF-realignment guides) are not obsolete and were not moved. Dated evidence
directories under `docs/validation/`, `docs/review/`, `docs/manuscript/` and
`docs/experiments/` are records by nature and stay where they are.

## Current authoritative documents

- Training data: [`examples/seq2neo/docs/TRAINING_DATA_GUIDE.md`](../seq2neo/docs/TRAINING_DATA_GUIDE.md)
- Cohort 63 methods: [`METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md`](../METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md)
- Dataset inventory: [`DATASET_INVENTORY.md`](../DATASET_INVENTORY.md)
- Optimization and label-QC guidelines: [`ENSEMBLEVAR_OPTIMIZATION_GUIDELINES.md`](../ENSEMBLEVAR_OPTIMIZATION_GUIDELINES.md)
- Consensus/rescue logic: [`consensus_logic_explained.md`](../consensus_logic_explained.md), [`rescue_workflow.md`](../rescue_workflow.md), [`CONSENSUS_RESCUE_EVIDENCE_CONTRACT.md`](../CONSENSUS_RESCUE_EVIDENCE_CONTRACT.md)
- Negative evidence gate: [`NEGATIVE_LABEL_EVIDENCE_GATE.md`](../NEGATIVE_LABEL_EVIDENCE_GATE.md)
- Re-consensus rerun: [`RECONSENSUS_RERUN.md`](../RECONSENSUS_RERUN.md)
- Duplicate source treatment and v3.5 preparation: [`experiments/wes-reference-label-audit-2026-11-19/`](../experiments/wes-reference-label-audit-2026-11-19/)

## Archived documents

### `dataset_labelling/`

| Document | Why obsolete | Superseded by |
|---|---|---|
| `THREE_CLASS_REFINED_REVIEW_20260918.md` | Self-declared historical review of the v1 three-class policy; measured Somatic losses | `METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md` |
| `SEPARATED_THREE_CLASS_V2.md` | Frozen pre-approval candidate policy; its own status note says "not training-approved" | `METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md` |
| `THREE_CLASS_COHORT_RERUN.md` | 2026-09 candidate-cohort rerun record (66 samples) | `RECONSENSUS_RERUN.md`, cohort 63 methods |
| `REFINED_COHORT_RERUN.md` | Frozen refined-policy cohort preparation (2026-09) | cohort 63 methods, re-consensus rerun |
| `RERUN_LABEL_ANOMALY_ANALYSIS.md` | 2026-09-01 anomaly analysis for three excluded samples | cohort 63 methods (samples excluded) |
| `backward_compatibility_validation.md` | Validation report for the old consensus refactor | current consensus docs and tests |
| `consensus_vcf_issues.md` | Documentation-consistency notes, already synchronized | `consensus_logic_explained.md`, `consensus_vcf_rules.md` |
| `rescue_vcf_issues.md` | Documentation-consistency notes, already synchronized | `rescue_workflow.md`, `rescue_vcf_rules.md` |
| `variant_consensus_and_rescue_rules.md` | Rules summary aligned to the retired `bin/vcf_utils/classification.py` | `CONSENSUS_RESCUE_EVIDENCE_CONTRACT.md`, unified classifier |

### `dataset_labelling/experiments_wes-reference-label-audit-2026-11-19/`

| Document | Why obsolete | Superseded by |
|---|---|---|
| `dataset-preparation-v3.2.md` | Earlier dataset preparation version | v3.5 (current) |
| `dataset-preparation-v3.2-review.md` | Review of v3.2 | v3.5 (current) |
| `dataset-preparation-v3.3_trial.md` | Trial of v3.3 | v3.5 (current) |
| `dataset-preparation-v3.4-review.md` | Review of v3.4 | v3.5 (current) |

`dataset-preparation-v3.4.md` is kept in place because v3.5 explicitly uses it
as the base specification for unchanged sections.

## Disposition of the remaining dataset/labelling documents (2026-12-08)

Rule: **keep** = current guidance or unique dated evidence; **archive** = only
superseded guidance whose content is replaced by a newer document. Dated
evidence is never "obsolete" - it is history that back-tracing needs.

### docs/ top level

| Document | Disposition | Role |
|---|---|---|
| `METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md` | keep | current methods reference for the approved cohort |
| `DATASET_INVENTORY.md` | keep | dataset inventory |
| `ENSEMBLEVAR_OPTIMIZATION_GUIDELINES.md` | keep | current optimization and label-QC guidance |
| `NEGATIVE_LABEL_EVIDENCE_GATE.md` | keep | current native-negative evidence notes |
| `CONSENSUS_RESCUE_EVIDENCE_CONTRACT.md` | keep | current consensus/rescue evidence contract |
| `consensus_logic_explained.md`, `consensus_vcf_rules.md` | keep | current consensus logic |
| `rescue_workflow.md`, `rescue_vcf_rules.md` | keep | current rescue workflow |
| `RECONSENSUS_RERUN.md` | keep | current consensus+rescue rerun runbook |
| `SEQC2_CONSENSUS_RESCUE_FINAL_REPORT.md` | keep | benchmark evidence record |
| `FASTQ_TO_RESCUED_VCF_FILTER_GUIDE.md`, `.zh.md` | keep | usage guide |
| `COSMIC_GNOMAD_USAGE_GUIDE.md` | keep | annotation guide |
| `MAF_FILTERING_COMPREHENSIVE_GUIDE.md`, `RNA_EDITING_*.md`, `VCF_REALIGNMENT.md`, `RNADNAVAR_WORKFLOW.md`, `usage.md`, `output.md`, `vcf_realignment_technical_report.md` | keep | pipeline feature guides (not dataset/labelling) |
| `HYBRID_*.md` | keep | pipeline feature investigations (not dataset/labelling) |

### examples/seq2neo/docs

| Document | Disposition | Role |
|---|---|---|
| `TRAINING_DATA_GUIDE.md` | keep | authoritative training-data guide |
| `data_split_strategy.md` | keep | design rationale retained by the training guide |
| `VARIANT_EVIDENCE.md` | keep | variant evidence semantics |
| `COHORT63_INFO_INTEGRATION.md`, `.json` | keep | cohort identity/provenance |
| `adr/` | keep | design decisions |

### docs/review (39 files)

Keep all in place as dated benchmark evidence; `SEQC2_AUTHORITATIVE_RESULTS.md`
is the entry point and `seqc2-*.md` hold the methodology. None is archived:
they are experiment records, not superseded guidance, and re-running the
benchmarks is not equivalent to the recorded evidence.

### docs/validation (5 dated directories)

Keep all in place as dated validation evidence for the three-class releases
(`three_class_*`, `separated_three_class_v2_20260919`).

### docs/experiments/wes-reference-label-audit-2026-11-19

Keep `dataset-preparation-v3.4.md` (base specification used by v3.5),
`dataset-preparation-v3.5.md` (current), `frozen-duplicate-source-treatment.md`
(current duplicate policy), `wes-alt2-pilot-design.md`, `wes-alt2-pilot-spec.md`,
`weekly-report-2026-11-20_26.md` (dated record) and `tickets/` (records).

### Known stale textual paths in frozen records (intentionally not rewritten)

- `docs/experiments/wes-reference-label-audit-2026-11-19/weekly-report-2026-11-20_26.md:504`
  lists the old `dataset-preparation-v3.4-review.md` path.
- `examples/seq2neo/data/processed/sample_manifest_rerun.tsv` status strings
  mention `docs/RERUN_LABEL_ANOMALY_ANALYSIS.md`.

These are immutable records/data; every link in a current document was
rewritten to the archived paths.

## Per-document disposition: docs/review (2026-12-08)

33 records stay as dated benchmark/experiment evidence; 5 clearly superseded
SEQC2 policy documents were archived to `seqc2_review/`.

| Document | Disposition | Reason |
|---|---|---|
| `SEQC2_POLICY_EVALUATION_FINAL.md` | archived | self-declared "retired SEQC2 consensus-only experiment" |
| `SEQC2_POLICY_EVALUATION_STATUS.md` | archived | status of the retired evaluation, superseded by the final/authoritative results |
| `SEQC2_CURRENT_NATIVE_EXPERIMENT_20260916.md` | archived | its own header says the indel refinement/rescue audit supersedes it |
| `SEQC2_UPDATED_POLICY_VALIDATION_INTERVIEW.md` | archived | pre-execution interview; superseded by `SEQC2_UPDATED_POLICY_VALIDATION_REPORT.md` |
| `SEQC2_OPTIMIZATION_FOLLOWUP.md` | archived | records accepted direction, not an implemented redesign; superseded by the executed experiments |
| `SEQC2_AUTHORITATIVE_RESULTS.md` | keep | entry point for the authoritative manual-method comparison |
| `SEQC2_VERIFIED_OUTPUTS_AND_ARCHIVE.md` | keep | verified VCF/workflow output bundle |
| `SEQC2_ARTIFACT_PROVENANCE.md` | keep | provenance schema for benchmark artifacts |
| `SEQC2_COMBINED_POLICY_20260914.md` | keep | frozen combined-policy record that was evaluated |
| `SEQC2_COMPREHENSIVE_REVIEW.md` | keep | consensus/RNA/rescue/realignment review evidence |
| `SEQC2_CROSS_DATASET_POLICY_RUNBOOK.md` | keep | reproducible benchmark and policy-freeze boundary |
| `SEQC2_DEVELOPMENT_PROTOCOL_20260916.md` | keep | approved split/selections protocol |
| `SEQC2_FP_FN_INFO_AUDIT.md` | keep | FP/FN and INFO audit evidence |
| `SEQC2_FP_FN_OPTIMIZATION_INTERVIEW.md` | keep | evidence collection record |
| `SEQC2_HISTORICAL_NATIVE_GATE_REPLAY.md` | keep | corrected historical replay comparison |
| `SEQC2_INDEL_POLICY_DECISION_20260914.md` | keep | bounded indel-policy decision evidence |
| `SEQC2_INDEL_RESCUE_FOLLOWUP_20260916.md` | keep | completed indel refinement round |
| `SEQC2_OPTIMIZED_METRICS_COMPARISON_20260916.md` | keep | optimized policy metrics evidence |
| `SEQC2_RESCUE_FP_INVESTIGATION.md` | keep | exploratory rescue FP evidence |
| `SEQC2_RESCUE_GATE_DOMAIN_AUDIT.md` | keep | rescue-gate domain audit |
| `SEQC2_RESCUE_OUTPUT_ADAPTER_20260916.md` | keep | experimental adapter scope record |
| `SEQC2_TRUTH_CHECK_SUPPLEMENT.md` | keep | truth-check and SNP-only FN attribution |
| `SEQC2_UPDATED_POLICY_VALIDATION_REPORT.md` | keep | frozen 20260914 validation report |
| `SEQC2_WAITING_PERIOD_PLAN.md` | keep | plan accepted during the realignment wait |
| `SEQC2_WES_WGS_POLICY_INVESTIGATION.md` | keep | shared-policy evidence audit |
| `C008801_REALIGNMENT_RUNTIME_AUDIT.md` | keep | runtime/integration audit (not a precision/recall result) |
| `CONSENSUS_NATIVE_POLICY_OPTIMIZATION_20260915.md` | keep | native consensus policy optimization record |
| `CONSENSUS_RESCUE_RUNTIME_AUDIT_2026-09-09.md` | keep | runtime and logic review |
| `CONSENSUS_STUB_CACHE_EXECUTION_20260914.md` | keep | executable validation evidence |
| `FROZEN_VALIDATION_REMAINING_WORK_20260916.md` | keep | full-input validation and retained-conflict review |
| `HG008_FROZEN_FULL_DOMAIN_VALIDATION_20260916.md` | keep | HG008 validation evidence |
| `HG008_FROZEN_POLICY_RESULTS_20260916.md` | keep | HG008 frozen-policy benchmark results |
| `REFINED_COHORT_PILOT_REVIEW_20260916.md` | keep | three-sample pilot review |
| `RESCUE_VERIFICATION_OUTCOME_CONTRACT_2026-09-09.md` | keep | approved rescue verification contract |
| `seqc2-benchmark-methodology.md` | keep | benchmark methodology audit |
| `seqc2-logic-evidence.md` | keep | logic evidence and causal hypotheses |
| `seqc2-rt-tools-evidence.md` | keep | RNA tumor/realignment/tool evidence |
| `seqc2-training-lineage.md` | keep | training-label lineage clarification |
| `seqc2-evidence/` | keep | supporting evidence bundle |

## Per-document disposition: docs/validation (2026-12-08)

All five bundles are kept in place as dated validation evidence (100 files).
Every file inside a bundle inherits that bundle's disposition.

| Directory | Files | Disposition | Reason |
|---|---:|---|---|
| `three_class_20260918/` | 16 | keep | dated three-class validation evidence |
| `three_class_postfix_20260918/` | 17 | keep | post-fix rescue-loss diagnosis evidence |
| `separated_three_class_v2_20260919/` | 54 | keep | policy validation evidence for separated three-class v2 |
| `three_class_pilot_review_20260919/` | 2 | keep | pilot review evidence |
| `three_class_cohort_20260921/` | 11 | keep | cohort verification and the `RELEASE_APPROVAL.json` sidecar - the authoritative approval record |
