## ADDED Requirements

### Requirement: Reproduce evidence before offering weak Germline controls

The export SHALL bind source identities and indexes and verify the matching normal evidence in the pinned native runtime.

#### Scenario: Donor-linked overlap

- **WHEN** the exact allele appears in a physical frozen-cache source under any alias of the donor
- **THEN** keep the row and all labels masked outside the opt-in weak roster

#### Scenario: Prior supplemental views

- **WHEN** a weak Germline control shares a donor and normalized allele with a previous shallow packet
- **THEN** record the overlap and expose the exact merge key

#### Scenario: Weak native feature replay

- **WHEN** the user explicitly tests the weak target
- **THEN** replay the frozen outputs and test a scratch step with default labels masked and the frozen checkpoint pinned

### Requirement: Audit existing one-fragment positive control coverage

The audit SHALL report exact counts, nearest same-alias counts or missing control coverage for each prioritized one-fragment disagreement and retain unset training targets.

#### Scenario: No valid existing match

- **WHEN** no eligible same-alias historical control exists
- **THEN** report the gap for later acquisition
