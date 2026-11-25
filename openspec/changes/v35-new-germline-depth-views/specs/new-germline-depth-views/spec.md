## ADDED Requirements

### Requirement: Export paired normal-only changes

The output SHALL preserve the original tumor input and the exact allele of every derived matched-normal view.

#### Scenario: Shallow but observed normal after thinning

- **WHEN** a whole-fragment draw produces normal depth between 1 and 19 inclusive
- **THEN** set an explicit weak Germline target while default and biological targets stay unset

#### Scenario: Related view replay

- **WHEN** multiple views derive from one source locus
- **THEN** assign one total opt-in weight to that locus and record the donor and allele for group assignment
