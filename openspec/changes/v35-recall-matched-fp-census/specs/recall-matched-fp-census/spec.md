## ADDED Requirements

### Requirement: Compare frozen predictions at shared recall

The audit SHALL compare archived canonical SNV calls at the DeepSomatic LL recall count using exact shared truth alleles and retain score ties.

#### Scenario: Frozen score replay

- **WHEN** exact shared LL truth is verified and a frozen score exists for each assessed published call
- **THEN** publish TP, FP and truth losses at the highest inclusive cutoff retaining at least 936 truth calls

### Requirement: Preserve variant evidence scope

The audit SHALL distinguish SNV support accounting, incomplete evidence, and indel evaluator rows.

#### Scenario: Whole WES question

- **WHEN** a 95 percent WES error accounting target is requested
- **THEN** include insertion and deletion evaluator rows and report the gap after the prioritized SNV strata

### Requirement: Bind cohort acquisition roles

The handoff SHALL inventory all 63 aliases and keep held roles consistent across donor aliases.

#### Scenario: Candidate nomination

- **WHEN** archived workflow annotations or original examples are considered for reuse
- **THEN** preserve exact-allele source provenance and keep their acquisition status distinct from eligibility for supervised training
