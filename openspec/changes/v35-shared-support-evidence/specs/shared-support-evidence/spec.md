# Shared support evidence

## ADDED Requirements

### Requirement: Reconcile distinct units and evidence types

The audit SHALL report fold-held views, distinct alleles and donors,
plus model-visible and independently counted fragment evidence for
both classes on shared support.

#### Scenario: Report the available comparison

- **WHEN** evidence and donor identities match the prior release
- **THEN** report exact shared-cell, failure-stratum and within-donor
  coverage with denominators and a decision about fitting

### Requirement: Preserve the published model-testing handoff

The audit SHALL replay the existing fold loader and leave all model
and dataset labels unchanged.

#### Scenario: Complete a read-only audit

- **WHEN** the audit finds limited or overlapping evidence
- **THEN** preserve the training packet and record the experimental limits
