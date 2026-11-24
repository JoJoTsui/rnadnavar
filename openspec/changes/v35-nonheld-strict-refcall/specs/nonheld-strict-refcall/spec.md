# Non-held strict RefCall controls

## ADDED Requirements

### Requirement: Preserve cohort and evidence provenance

The review SHALL reproduce the complete eligible archived roster, its
frozen predictions, and the original weak-target evidence decisions.
Held cohort donors and exact held and protected alleles SHALL remain
excluded.

#### Scenario: Recheck an age-blocked candidate

- **WHEN** a candidate passes both reciprocal evidence gates and is
  blocked by index age
- **THEN** rebuild indexes in scratch and repeat feature and evidence
  checks
- **AND** publish a weak Reference control only after the existing
  admission rule passes, with default and biological targets unset
