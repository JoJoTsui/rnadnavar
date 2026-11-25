## ADDED Requirements

### Requirement: Measure acquisition in the five target groups

The acquisition ledger SHALL report exact SNV support, original emission, independent negative evidence, frozen-model prediction, and novel admitted examples for each target group and linked donor group.

#### Scenario: An exact tumor allele has one clean supporting fragment

- **WHEN** the original paired normal has at least 24 clean Q20 fragments, at least ten REF and ten ALT, 35–65% ALT, both ALT orientations and at most 10% ambiguous observations, with at least one clean tumor ALT fragment and allele-specific population AF of at least 0.1%
- **THEN** the allele may enter weak Germline review after ordinary producer replay and frozen novelty checks, with the class target derived from the matched-normal evidence and with default and biological targets masked

#### Scenario: A caller disagreement lacks independent evidence

- **WHEN** the candidate has a matching FP support pattern or a frozen Somatic prediction but its biological class is unresolved
- **THEN** retain the candidate as masked evidence for follow-up

### Requirement: Match the FP evidence distribution

The acquisition report SHALL cross-tabulate the target groups against normal read coverage and whether ALT is observed, compute the share of archived FP proxies in cells supported by qualified examples, and disclose sample diversity and frozen-model disagreement counts per cell. Treat 95% as the benchmark-weighted preparation target and report subsequent FP reduction separately.

#### Scenario: Archived normal depth is below the reporting boundary

- **WHEN** the native normal read depth is below 20
- **THEN** keep the result in the benchmark evidence report and evaluate supplement eligibility using the candidate's documented label-evidence route
- **AND** apply a hard depth requirement only where that route needs a minimum depth to support its inference

#### Scenario: A support group is present with a different normal-evidence context

- **WHEN** the verified examples occupy a different normal-evidence cell from the benchmark errors
- **THEN** report the observed coverage gap and direct subsequent acquisition to the uncovered cells

### Requirement: Assemble a fit-ready canonically grouped release

The merge SHALL select one canonical sample per verified donor or shared sequencing source, exclude matched alleles from all linked frozen partitions, reconcile labels and feature checksums, and retain separate counts of readily classified controls and model disagreements.

#### Scenario: The five groups have verified fit-ready examples

- **WHEN** all five groups have evidence-supported fit examples and feasible protected Somatic comparisons
- **THEN** compare the same initialization, baseline data, training schedule, and operating recall with and without the supplement and report both aggregate and per-group FP and truth changes
