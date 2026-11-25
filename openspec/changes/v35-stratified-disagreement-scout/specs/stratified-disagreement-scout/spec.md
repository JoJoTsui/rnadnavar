## ADDED Requirements

### Requirement: Select cases before observing scores

The scout SHALL use a fixed per-sample and source-stratum budget, a stable selection hash, and canonical fit samples.

#### Scenario: Historical review already examined an allele

- **WHEN** the candidate has an exact group and allele match in the prior queue or scout
- **THEN** exclude it before sampling and retain the source denominator for newly eligible rows

### Requirement: Keep label evidence independent of model prediction

The scout SHALL report the frozen call, native read support, and targeted Q20 evidence for model Somatic disagreements.

#### Scenario: A disagreement cannot be qualified

- **WHEN** the label evidence required by the applicable lane is missing
- **THEN** keep the target unset and record the applicable evidence
