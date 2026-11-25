# Paired ALT placement diagnostic

## ADDED Requirements

### Requirement: Preserve molecular and assay identity

The placement audit SHALL bind the three natural disagreements and
six same-aliquot historical controls to exact source alignments and
mate identities. The full-read and aligned-segment assays SHALL
report their coverage separately.

#### Scenario: Evidence from both ALT mates

- **WHEN** both mates have adequate source coverage and a stronger competing placement in each query view
- **THEN** require same contig, orientation, and close focal positions in every view before reporting a paired lead
- **AND** preserve all class targets as unset throughout the diagnostic
