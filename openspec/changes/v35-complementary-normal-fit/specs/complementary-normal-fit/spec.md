# Complementary-label shallow-normal fit

## ADDED Requirements

### Requirement: Fit only the exclusion objective contrast

Only fit views derived from one normal library SHALL receive the opt-in
Somatic exclusion. Both arms SHALL preserve the same input rows,
weights, distillation objective and optimizer schedule. The model
backbone SHALL remain equal to the frozen checkpoint.

#### Scenario: Evaluate a fitted head

- **WHEN** both arms have produced predictions on all fixed panels
- **THEN** reconcile candidate identities and paired Somatic gains and
  losses at the existing decision rule
- **AND** preserve the frozen checkpoint unless the treatment improves
  technical and held weak-Germline endpoints while retaining every
  baseline Somatic call in the held and protected panels
