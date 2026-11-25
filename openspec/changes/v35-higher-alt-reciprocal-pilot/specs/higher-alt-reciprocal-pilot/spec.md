## ADDED Requirements

### Requirement: Count exact paired-mate evidence

The census SHALL preserve all focal base observations while counting evidence at the fragment level.

#### Scenario: Mate includes a third base

- **WHEN** focal ALT is seen and either mate contains more than one observed base
- **THEN** classify ambiguity and exclude the fragment from exact reciprocal counts

### Requirement: Export narrowly evidenced higher-ALT weak controls

The extension SHALL assign only explicit weak Reference targets after exact raw and native evidence, normal and RNA checks, and frozen-cache exclusion.

#### Scenario: Native and raw observations disagree

- **WHEN** either method fails to account for all native ALT observations as exact reciprocal fragments
- **THEN** retain the feature and mask every training target
