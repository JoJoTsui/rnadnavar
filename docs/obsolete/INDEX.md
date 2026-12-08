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
