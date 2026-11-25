## ADDED Requirements

### Requirement: Compare one-fragment calls at fixed benchmark recall

The assay SHALL bind archived score, exact GRCh38 allele, treatment of overlapping model modes and support eligibility, and count matched sites and raw replay separately.

#### Scenario: A truth allele fails exact raw replay

- **WHEN** the archived truth lacks the exact one-fragment geometry in the raw recount
- **THEN** count the raw replay failure and omit that matched set from the complete-case LL feature comparison

### Requirement: Compare the separate library at measured coverage

The assay SHALL report clean tumor ALT and any cleanly observed normal ALT separately, with explicit joint coverage and matched-set denominators.

#### Scenario: Replicate coverage is shallow

- **WHEN** either IL role has fewer than 20 eligible templates
- **THEN** exclude that allele from the joint coverage contrast and preserve its raw observations

### Requirement: Preserve preparation boundaries

The assay SHALL preserve the benchmark evaluation partition and leave cohort targets unset.

#### Scenario: A cohort candidate differs from observed benchmark features

- **WHEN** a candidate lies outside a benchmark feature range
- **THEN** retain the feature and evidence status without assigning a training label
