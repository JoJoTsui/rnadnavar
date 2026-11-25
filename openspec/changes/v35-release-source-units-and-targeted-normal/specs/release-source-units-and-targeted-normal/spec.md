## ADDED Requirements

### Requirement: Canonicalize the complete release cohort

The release audit SHALL assign each alias to one linked donor or sequencing-source group, preserve the official roles, propagate any official reserve assignment to its entire linked group, and use the existing canonical fit specimen for each eligible group.

#### Scenario: A leave-out shares a donor with training aliases

- **WHEN** the release aliases link by recorded donor or verified shared sequencing input
- **THEN** the group remains outside fit and a repeated genomic allele from separate groups retains its own evidence identity

### Requirement: Target missing evidence directly

The acquisition audit SHALL rank missing tumor-support and matched-normal evidence cells by archived FP burden and recount the naturally emitted one-fragment leads without assigning a target from cross-normal recurrence alone.

#### Scenario: The exact allele recurs in another normal

- **WHEN** another canonical fit normal contains exact ALT evidence
- **THEN** record the supporting fragment denominator and index provenance, and carry the origin allele forward for independent evidence review with its target masked
