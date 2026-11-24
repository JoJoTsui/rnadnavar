# Weak Reference ablation

## ADDED Requirements

### Requirement: Fit only the approved weak controls

The trial SHALL fit the final classification layer on the approved fit
donor with the fixed design. The baseline and all source objects SHALL
remain unchanged.

#### Scenario: Run the paired fit

- **WHEN** the pinned controls are decoded in the optimization worktree
- **THEN** 14 fit controls may supply the explicit weak target and five held
  controls supply evaluation only

### Requirement: Separate evidence classes in the evaluation

The result SHALL report held-control loss, cohort prediction movement and
SEQC2 truth retention separately. No thresholds SHALL be selected from SEQC2.

#### Scenario: Report mixed evaluation sources

- **WHEN** the paired arms run on the frozen evaluation inputs
- **THEN** cohort changes remain unlabeled and the paired protected panel
  documents truth-positive losses, if any
