## ADDED Requirements

### Requirement: Reproduce exact fragment evidence by library

The assay SHALL use the bound Q20 template policy and keep origin tumor measurements separate from other-donor normal measurements.

#### Scenario: ALT clipping differs between origin and other normals

- **WHEN** soft clipping recurs in separate normals but a matching signature is absent in origin tumor fragments
- **THEN** report both distributions and keep the origin label masked

### Requirement: Review competing read placement without relying on the focal allele

The assay SHALL compare original and masked focal reads against the same reference placement database.

#### Scenario: Source placement lacks required aligned coverage

- **WHEN** either allele view cannot be compared at the origin
- **THEN** report an unassessable result and leave training targets unset
