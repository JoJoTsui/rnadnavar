## ADDED Requirements

### Requirement: Replay the archived candidate policy

The audit SHALL bind the archived producer and policy and verify source-equivalent reads in the bounded probe windows.

#### Scenario: A supplied allele can reach ordinary discovery

- **WHEN** publication contains the exact contig, position, reference and alternate key
- **THEN** record the candidate as emitted and reconcile it with the producer diagnostic

### Requirement: Keep emission and biological labels independent

The audit SHALL leave targets masked and retain separate denominators for unsupported, rejected and emitted exact probes.

#### Scenario: A model Somatic disagreement emits naturally

- **WHEN** the bounded producer replay emits a probe
- **THEN** retain it for evidence review without assigning an FP or training label
