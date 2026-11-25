## ADDED Requirements

### Requirement: Report exact preparation state

The progress ledger SHALL account for all 58 official training aliases with candidate, pilot-fit and newly admitted supervised counts per alias.

#### Scenario: Training alias linked to reserved donor

- **WHEN** an official training alias belongs to a reserved donor and has only inventory coverage
- **THEN** retain its official roster membership and report its evaluation role and inventory-only state

### Requirement: Validate opt-in and archived controls

The runtime test SHALL use the pinned native model and preserve default weak-target masks while separately checking explicit weak targets.

#### Scenario: Legacy weak Reference packet

- **WHEN** an archived weak Reference packet is loaded through the native collator
- **THEN** reconstruct omitted allele metadata, verify archived outputs and complete one scratch optimizer step without publishing weights

#### Scenario: Existing Somatic views and Germline folds

- **WHEN** the existing model-test and fold packets are replayed
- **THEN** reproduce Somatic control outputs and verify explicit fit and masked held-fold targets
