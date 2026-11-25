## ADDED Requirements

### Requirement: Audit exact evidence and keep targets masked

The audit SHALL bind each prioritized allele to its archived workflow and DeepSomatic records and preserve training-target masks.

#### Scenario: Exact caller disagreement

- **WHEN** one exact ensemble and one exact DeepSomatic record are found
- **THEN** record both source classifications without inferring a new training label

### Requirement: Replay same-alias test controls

The test SHALL use public runtime interfaces to verify same-alias ALT2 historical Somatic controls and retain preferred controls by native counts.

#### Scenario: Approximate candidate replaces a missing control

- **WHEN** matched normal ALT and one-concordant-fragment evidence reproduce without exact depth agreement
- **THEN** export an approximate masked test fixture and preserve the depth distance

### Requirement: Start the indel candidate lane

The scout SHALL enumerate exact normalized indel disagreements with variant type and source receipt.

#### Scenario: Candidate belongs to an indel source disagreement

- **WHEN** an ensemble NoConsensus indel has an exact DeepSomatic RefCall or Germline record
- **THEN** retain it as an unlabeled candidate for the indel evidence lane
