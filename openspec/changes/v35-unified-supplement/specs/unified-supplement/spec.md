# Unified supplementary dataset requirements

## ADDED Requirements

### Requirement: One admission policy

The build SHALL admit only existing evidence-route-qualified Reference and Germline negatives with ordinary feature replay, frozen novelty, and a canonical fit identity. Caller status and frozen model scores nominate or rank candidates. Protect an adjudicated or credible Somatic conflict with abstention. Existing weak targets retain the opt-in distinction and do not count toward default supervised coverage.

#### Scenario: An exact RefCall is otherwise unresolved

- **WHEN** the variant has a caller RefCall but native evidence leaves a compatible somatic allele
- **THEN** it remains masked and the report records the reason

#### Scenario: Original and supplemental evidence enter the same policy

- **WHEN** a label resolver evaluates a canonical donor and normalized allele
- **THEN** reuse the release nomination precedence and keep records in one schema with origin and evidence versions. Retain frozen targets in the paired pilot and record incompatible claims. Automatically emit a supplement target only from a hash-bound, allele-matched verified route after the fit, novelty, feature, and applicable haplotype checks. Mask unsupported or contradictory evidence. Review a predeclared sample of decisions for verification.

### Requirement: Count and weigh audited evidence

The evaluation SHALL provide a fail-closed verifier. It reads a frozen benchmark FP-stratum profile and an upstream admission ledger, keeps supervised and weak evidence separate, requires donor and row floors for each cell, reports cell mass and missing cells, and blocks the whole-WES result when an SNV, insertion or deletion benchmark denominator is missing in either arm. Compare stratified totals within kind. Report combined coverage as FP-count-weighted, with unknown cells carrying their original FP mass and qualifying zero coverage.

#### Scenario: Only SNV results are available

- **WHEN** benchmark and supplement coverage are available only for SNVs
- **THEN** report SNV coverage and block the whole-WES gate with explicit missing denominators

#### Scenario: Two linked aliases nominate one variant

- **WHEN** the row is repeated in one linked donor or sequencing-source group
- **THEN** count the allele once after canonicalization and require input novelty and feature-replay receipts

### Requirement: Verify negative selection and mandatory indels

The study SHALL freeze the metric profile and the labeling rules before evaluation. Generate a reproducible donor- and evidence-stratified audit of selected negatives, masked near-misses, and protected somatic controls. Use haplotype-aware equivalence and replay for indels, with insertions and deletions evaluated separately. Report observed disagreements and uncertainty with donor-aware inference and preserve records of all adjudication exclusions. Require 95% FP-weighted representation overall and at least 95% within SNVs and pooled indels in each arm, with verifiable insertion and deletion representation separately. A full gate requires both valid coverage and negative-label audit receipts.

#### Scenario: Candidate count reaches the planning target

- **WHEN** there are enough nominations to fill the working size targets but clinical or native evidence and verification are incomplete
- **THEN** keep the rows masked and leave the final release blocked

#### Scenario: Model disagreements and truth controls enter review

- **WHEN** confirmed negatives, weak targets, masked nominees, or protected positives are sampled for verification
- **THEN** use a frozen donor- and evidence-stratified draw with denominators for each lane and all selected positive controls. Keep donor, allele, model score, label, lane and seed in restricted records. The first-pass reviewer sees only a blind ID, variant kind and molecular counts. Treat missing evidence as unavailable. Validate exact-allele claims independently of caller nominations and score. Automated evidence routes can admit a case, with blinded review used to validate sampled decisions.
