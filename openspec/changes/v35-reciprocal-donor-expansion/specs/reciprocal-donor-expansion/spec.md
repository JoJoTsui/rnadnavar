## ADDED Requirements

### Requirement: Sample across official fit donors without model scores

The auditor SHALL select exact source alleles independently of frozen model predictions and preserve separate ALT3 and ALT4 quotas.

#### Scenario: Earlier pilot donor

- **WHEN** the candidate aliases share the earlier pilot donor identity
- **THEN** exclude those aliases from this expansion

### Requirement: Qualify origin evidence before any candidate export

The auditor SHALL compare Q20 paired observations and exact workflow records before constructing native model inputs.

#### Scenario: Candidate reaches native preparation

- **WHEN** the source variant clears the raw mate and normal screen and matches one archived NoConsensus record
- **THEN** retain the native qualification and frozen model prediction with default targets masked
