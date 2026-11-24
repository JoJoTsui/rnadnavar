# Balanced shallow-normal controls

## ADDED Requirements

### Requirement: Bind positive controls to the released weak labels

The scout SHALL match exact cohort DNA-consensus alleles to the approved
logical train index and retain native support values.

#### Scenario: Reconcile positives in the donor frame

- **WHEN** a historical positive is discovered
- **THEN** its release allele, training index class, sample and support
  determine eligibility independently of the model prediction

### Requirement: Demonstrate support before balanced fitting

The outcome SHALL report shared support by donor fold, coverage of the
retained-ALT stratum and native loading. It SHALL keep the fit held if
the needed positive coverage is absent.

#### Scenario: Package an incomplete support frame

- **WHEN** one or more required strata are unsupported
- **THEN** publish verified controls for model testing and keep the
  production checkpoint and training labels intact
