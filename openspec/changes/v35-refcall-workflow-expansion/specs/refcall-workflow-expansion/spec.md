# Workflow-only RefCall expansion

## ADDED Requirements

### Requirement: Preserve score-blind discovery and independent eligibility

The roster SHALL declare donor, source and exact candidate denominators
before frozen scoring. All records SHALL maintain exact sample and
allele identity with no protected overlap.

#### Scenario: Review a workflow candidate after scoring

- **WHEN** an exact candidate meets strict native ALT2 support
- **THEN** release replayable test features and report raw-archive
  membership separately from evidence and frozen score
- **AND** keep default training labels unset and classify unmatched or
  ambiguous archive records as unknown
