## ADDED Requirements

### Requirement: Distinguish read evidence from sample-level recurrence

The audit SHALL reproduce the two focal sample/allele observations from their pinned alignments, count overlapping mates as one fragment, and describe local nonfocal events and competing placements in both the original and focal-masked view against the pinned reference.

#### Scenario: Cross-sample recurrence is unresolved

- **WHEN** the shared allele is reproduced
- **THEN** the receipt records the observations by source, covers matched reference reads and natural Somatic controls, and states the placement search limits without adding a training label
