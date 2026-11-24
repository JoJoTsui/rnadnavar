# Matched geometry projection fit

## ADDED Requirements

### Requirement: Compare only the added exact fragment fields

The two fit arms SHALL preserve the identical DNA inputs, weak target
weights, optimizer schedule and frozen backbone.

#### Scenario: Apply the holdout gate

- **WHEN** both projection heads have completed their matched fits
- **THEN** compare fixed held calls and preserve the frozen checkpoint
  unless the exact head meets both efficacy and paired recall requirements
