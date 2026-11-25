## ADDED Requirements

### Requirement: Test causal sensitivity to visible fragment support

The pilot SHALL start from source-deduplicated, frozen-novel Germline parents, retain complete original templates in all perturbed views, and separately report candidate emission and frozen predictions for unchanged, tumor-reduced, and matched-depth normal conditions.

#### Scenario: A known Germline parent has an original two-mate ALT fragment

- **WHEN** retained original alignments create a tumor view with one concordant ALT fragment
- **THEN** the replay reports unchanged and reduced tumor scores, compares six-template normal views with and without ALT, reconciles normal depth and producer emission, and leaves default and observational training targets masked

#### Scenario: The parent supports a covered normal comparison

- **WHEN** the selected source normal has at least 20 pure REF and 10 pure ALT fragments
- **THEN** the receipt includes matched 20-template normal views as an exploratory extension, reports native read depth, and keeps the observations outside the canonical packet
