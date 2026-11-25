# Native molecule benchmark

## ADDED Requirements

### Requirement: Measure fragment geometry on the complete archived called frame

The evidence SHALL retain linked exact keys, benchmark labels,
publisher AD, model-accepted native reads, high-quality fragments,
and paired corrected and uncorrected pileups. Both LL modes SHALL
reuse identical DNA evidence, with separate evaluation denominators.

#### Scenario: A native ALT2 example represents one ALT fragment

- **WHEN** two high-quality ALT mates support one reciprocal fragment
- **THEN** record its native depth and counterpart observations before
  any corrected-ALT2 selection
- **AND** report its benchmark truth class and within-policy overlap
  transition separately from a model or training label
