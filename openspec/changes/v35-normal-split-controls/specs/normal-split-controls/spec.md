# Same-normal model-test controls

## ADDED Requirements

### Requirement: Release reproducible same-library controls

The data packet SHALL bind the archived exact keys, normal alignments and
indexes, reference, checkpoint and extraction runtime. Fragment identity
SHALL assign a fragment to one arm regardless of read order. Each admitted
locus SHALL have both role orientations with inactive targets.

#### Scenario: Test suitability for the strict RefCall lane

- **WHEN** native model scoring and packet replay complete
- **THEN** report support overlap with archived cohort disagreements and
  count strict ALT2 controls independently of coarse support bins
- **AND** keep the release at model-testing status if the strict hard
  phenotype is absent
