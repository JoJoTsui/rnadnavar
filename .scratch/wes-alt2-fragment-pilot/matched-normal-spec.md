# Corrected ALT2 matched-normal diagnostic spec

## Problem statement

The development overlap cutoff did not touch the false positives in the corrected ALT2 stratum. Their relationship with independently counted normal support is unknown.

## Solution

Produce a reproducible correct-ALT2 counterfactual report at the existing final-VCF benchmark seam, using a fixed normal-evidence rule and complete exact-allele coverage.

## User stories

1. As a benchmark operator, I want paired DNA and DNA+RNA metrics for a fixed normal-evidence contrast so that I can decide whether it merits independent calibration.
2. As a reviewer, I want a complete exact-allele join, explicit missing evidence, and preserved tumor truth denominators so that unavailable normal reads cannot alter apparent recall.

## Implementation and testing decisions

- Authenticate raw inputs and count the protocol normal with the same independent observation filters as the tumor. Preserve missing normal observations in the evidence table and count them separately.
- Read verified frozen tumor counts and exact WES evaluation attempts. Require a normal evidence entry for every corrected ALT2 allele in either callset and the truth. Apply only the predeclared rule in development and show exact lost truth alleles. Require the exact supported archived tumor and normal counting methods so that the overlap-disabled control cannot define corrected ALT2. Keep legacy gate and locks byte-identical.
- Test through the diagnostic CLI with matched-normal ALT evidence, missing normal observations, and a missed ALT2 truth. Verify the report on archived BAM and call artifacts.

## Out of scope

Threshold selection on the archived cohort, calibration or promotion, label admission, and changing production candidate or model policies.
