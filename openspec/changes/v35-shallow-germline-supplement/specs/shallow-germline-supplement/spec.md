# Shallow-normal Germline training supplement

## ADDED Requirements

### Requirement: Publish an exact weak-label feature packet

The experiment SHALL export source-bound native features and per-fold
opt-in labels for supported, shallow-normal Germline controls.

#### Scenario: Build the training packet

- **WHEN** the archived whole-fragment draw is replayed
- **THEN** tumor features remain identical and the weak label is eligible
  only at measured pre-cap depth 1–19 and on the fit side of that fold

### Requirement: Evaluate by donor and protect SEQC2 positives

The experiment SHALL compare held-out donors using the fixed model rule
and evaluate each model against the frozen protected LL/IL panel.

#### Scenario: Assess whether to promote

- **WHEN** paired cohort and SEQC2 outputs are reconciled
- **THEN** the result reports differences by fold and unique locus and
  records any protected Somatic loss before a promotion decision
