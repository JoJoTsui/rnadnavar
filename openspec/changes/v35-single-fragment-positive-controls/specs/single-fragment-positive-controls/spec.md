# Exact-support Somatic control views

## ADDED Requirements

### Requirement: Preserve paired context and label provenance

A released pair SHALL bind an approved historical Somatic source and
the exact target support vector for its aliquot. Both views SHALL
match in normal features and accepted count vectors. One view SHALL
contain the original concordant ALT pair, and the other SHALL
contain the two distinct ALT fragments.

#### Scenario: Use matched views for model testing

- **WHEN** both views reload and reproduce frozen predictions
- **THEN** publish them with their source and arm identity
- **AND** report paired transitions with all generated and unresolved targets unset
