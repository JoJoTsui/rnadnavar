## ADDED Requirements

### Requirement: Check SNV novelty across linked sources

The export SHALL bind a GRCh38 SNV to its official source group and examine its raw and normalized representations in the verified frozen cache.

#### Scenario: A sibling alias contains the candidate

- **WHEN** any linked alias contains the same SNV in any frozen partition
- **THEN** record the alias and partition and exclude the group and allele from training export

### Requirement: Preserve weak target boundaries

The export SHALL publish at most one feature view for a linked group and allele with an eligible, consistent weak target.

#### Scenario: Source proposals disagree

- **WHEN** proposals for a group and allele have different opt-in targets
- **THEN** mask the group and record the conflict

#### Scenario: The allele is novel but lacks a qualified target

- **WHEN** the current packet has no eligible weak target for a novel allele
- **THEN** report the nomination with no training target
