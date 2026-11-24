# Symmetric training bank

## ADDED Requirements

### Requirement: Use disjoint sources and equal treatment

The bank SHALL preserve donor and allele disjointness from the
regression panel and use identical fragment draws for both weak
classes.

#### Scenario: Publish exact pairs

- **WHEN** views pass the native retained-support checks
- **THEN** include one-to-one donor and exact-count matches only, and
  retain every unused or excluded view in the provenance ledger

### Requirement: Test explicit weak-label loading

The loader SHALL retain inference ignore labels by default and SHALL
verify finite loss with explicit weak-label training use.

#### Scenario: Load the handoff

- **WHEN** the native model-test command succeeds
- **THEN** publish checksum-bound features and record that no weights changed
