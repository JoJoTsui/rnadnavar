## ADDED Requirements

### Requirement: Acquire canonical two-ALT candidates before scoring

The scout SHALL use only canonical fit samples, exclude linked historical identities, record selection denominators, and retain exact Q20 support groups.

#### Scenario: Two ALT reads are paired on one fragment

- **WHEN** Q20 evidence shows one exact concordant ALT pair
- **THEN** place the allele in the one-fragment review group

### Requirement: Require ordinary emission and preserve labels

The scout SHALL score candidates only after receipt-bound producer emission with two ALT observations and keep default labels masked.

#### Scenario: An emitted allele has insufficient label evidence

- **WHEN** the frozen model calls Somatic and qualification evidence is incomplete
- **THEN** preserve the disagreement and keep the training target unset
