## ADDED Requirements

### Requirement: Audit pilot evidence against the benchmark

The audit SHALL account for the exact canonical-SNV denominator and distinguish an archived mixed-fragment bound from confirmed reciprocal REF/ALT evidence.

#### Scenario: Profile-compatible missing geometry

- **WHEN** a baseline call meets the depth and ALT profile but the archived fragment geometry is unavailable
- **THEN** retain its missing-evidence status and recount the original reads before interpreting eligibility

### Requirement: Compare residual evidence groups at fixed recall

The audit SHALL apply the recorded inclusive score cutoff and preserve all truth and FP counts.

#### Scenario: One-fragment class overlaps true variants

- **WHEN** the residual count includes true variants in the dominant FP group
- **THEN** report both counts without changing labels or deploying a veto
