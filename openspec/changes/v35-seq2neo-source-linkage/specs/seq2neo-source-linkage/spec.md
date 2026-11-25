## ADDED Requirements

### Requirement: Bind the official cohort to configured public DNA sources

The audit SHALL account for both DNA roles in each of the 58 official aliases, compare local samplesheet bindings, and record missing public metadata.

#### Scenario: Two accessions contain the same read stream

- **WHEN** different run accessions have the same ReadHash, spot count and base count
- **THEN** record them in one source group and disclose donor, role, and pilot-partition differences

### Requirement: Distinguish split evidence

The audit SHALL report shared-source links and chromosome overlap at the relevant split definitions.

#### Scenario: Related sources occur across cache partitions

- **WHEN** a shared source appears in multiple frozen indexes
- **THEN** check the indexed chromosomes and state whether the observed partition is donor-held or chromosome-held

### Requirement: Preserve label boundaries

A shared DNA source SHALL count once for independent evidence and all linked aliases SHALL be included in novelty checks.

#### Scenario: Two alignments of the same source support one candidate

- **WHEN** the two alignments agree and independent label evidence is unavailable
- **THEN** record processing agreement and leave the supervised target unset
