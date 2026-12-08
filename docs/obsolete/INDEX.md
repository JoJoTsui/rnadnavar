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
