## ADDED Requirements

### Requirement: Count exact allele recurrence by donor

The audit SHALL compare exact normalized caller records across authorized pilot-fit aliases and collapse repeat aliases of a donor.

#### Scenario: Multiple aliases from one donor

- **WHEN** the same allele appears in multiple aliases with the same donor suffix
- **THEN** count the donor once per recurrence category and exclude every alias of the origin donor

### Requirement: Verify normal observations separately

The audit SHALL report adequately covered normal observations, ALT template counts and recurrence seen in other tumors as distinct measurements.

#### Scenario: Recurrent RefCall without origin evidence

- **WHEN** recurring caller or normal evidence is available from other donors
- **THEN** prioritize review and keep the origin training target unset
