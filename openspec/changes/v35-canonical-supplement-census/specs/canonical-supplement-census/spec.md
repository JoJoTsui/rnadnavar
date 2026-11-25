## ADDED Requirements

### Requirement: Use one sample per fit source group

The census SHALL use a deterministic canonical sample for every fit group and record the selection before candidate measurement.

#### Scenario: Aliases reuse the sequencing source

- **WHEN** a fit group has multiple usable aliases
- **THEN** select one using input availability and index provenance with a stable alias tie-breaker

### Requirement: Inventory exact candidates with source provenance

The census SHALL record all primary-contig exact sequence alleles nominated by singleton workflow NoConsensus or singleton DeepSomatic RefCall or GERMLINE, with available source memberships and tumor caller depth and ALT counts.

#### Scenario: Both sources contain the same allele

- **WHEN** an exact allele occurs in both sources from the selected sample
- **THEN** report one candidate with the qualifying source memberships and preserve approved workflow class collisions

### Requirement: Preserve evidence and completeness

The census SHALL publish per-sample outputs and checksums only after the inputs and stream ordering are verified.

#### Scenario: Only VCF support has been measured

- **WHEN** a VCF suggests a support stratum
- **THEN** treat it as a nomination and retain fragment geometry and training target as unmeasured


### Requirement: Enforce canonical samples in the weak export

The opt-in SNV export SHALL bind the complete canonical roster by checksum and allow training features only from the selected alias for each fit source group.

#### Scenario: Sibling views contain different eligible alleles

- **WHEN** two linked aliases contain different eligible alleles
- **THEN** retain the noncanonical records in the ledger and export features from the canonical sample only
