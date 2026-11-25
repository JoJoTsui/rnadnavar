## ADDED Requirements

### Requirement: Recount the complete priority SNV queue

The review SHALL account for each exact priority pilot-fit SNV, group quality-passing read observations by template, and report the existing normal evidence outcome.

#### Scenario: Normal evidence remains insufficient

- **WHEN** matched normal template depth or allelic balance fails the existing rule
- **THEN** record the observed evidence and keep the training target masked

### Requirement: Recount the covered deletion across equivalent anchors

The review SHALL count support for locally equivalent deletion placements across distinct read fragments.

#### Scenario: Concordant observations belong to one fragment

- **WHEN** two reads from one fragment align to an equivalent deletion placement
- **THEN** report both read observations and one supporting fragment

### Requirement: Verify the mixed weak-label engineering path

The test SHALL run the explicit opt-in weak labels in the native runtime with a scratch final layer and preserve checkpoint integrity.

#### Scenario: Existing mixed weak bundle

- **WHEN** 22 weak Reference and six weak Germline examples pass the loader
- **THEN** preserve default masks, test one scratch update, and report engineering readiness
