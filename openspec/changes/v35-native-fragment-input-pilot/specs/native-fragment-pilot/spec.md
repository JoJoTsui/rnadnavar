# Native fragment projection

## ADDED Requirements

### Requirement: Fit two matched projections without changing the frozen model

Both arms SHALL load the same checkpoint and training rows with equal
optimizer budgets and identical read-count inputs.

#### Scenario: Compare added fragment evidence

- **WHEN** the exact sidecar and matched control reproduce frozen scores
- **THEN** fit only the opt-in projection and retain protected rows for evaluation
