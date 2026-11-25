## ADDED Requirements

### Requirement: Compare the incremental supplement under a fixed fit recipe

The paired experiment SHALL preserve held donor and exact allele separation and use the same initializer, anchors, weights per locus and update schedule in both arms.

#### Scenario: Extension donor is held

- **WHEN** a derived view comes from a donor held by that fold
- **THEN** exclude its donor and allele from the fit inputs and evaluate it only with the corresponding held head

### Requirement: Verify protected recall before promotion

The experiment SHALL compare the two fitted heads on the same archived protected controls and report recall effects relative to the frozen model.

#### Scenario: The protected set is a selected panel

- **WHEN** the evaluation uses the fixed LL and IL protected view panel
- **THEN** report the paired protected outcomes separately from any full benchmark claim
