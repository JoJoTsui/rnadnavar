# WES ALT2 fixed-candidate follow-up specification

## Problem statement

A large part of the apparent two-observation false-positive excess is consistent with overlapping mates. A raw support cutoff has already caused material SNV recall loss. The retraining study also lacks admitted training labels and a suitable independent calibration frame.

## Solution

Add a paired fixed-call evaluation to the existing WES scoring CLI. Use complete, independently derived exact-allele count tables with overlap correction off and on. Keep this diagnostic out of the calibration and release decisions. Continue the evidence review and compile an actionable independent-data dossier while the diagnostic runs.

## User stories

1. As a benchmark operator, I want the same normalized calls and truth in each arm so that the measured change comes from a declared evidence policy.
2. As a reviewer, I want both read-policy strata and a fixed corrected truth stratum so that a changing evidence denominator cannot masquerade as higher precision.
3. As a model operator, I want exact lost truth alleles and reduction in false positives so I can evaluate the recall cost in both modalities.
4. As a reviewer, I want input binding, coverage and fail-closed validation so that a partial or mismatched count table cannot yield a verdict.
5. As a curator, I want leads for independent label evidence and calibration data to retain their provenance and readiness state.
6. As an operator, I want the exact matched workload qualified on the optimization checkout before any G3 release.

## Implementation decisions

- Use a development-only companion CLI for two exact tumor-DNA evidence tables and both modality attempt directories. Reuse the existing final-VCF scoring and evaluator reconciliation. Preserve the original scorer bytes because existing fit and lock artifacts bind its exact hash.
- Authenticate both evidence sources through the existing frame and exact-count contract. Require identical evidence key sets and coverage of all truth and query SNVs. Record the declared policies and the count of alleles and transitions on that frame. The two policy inputs are explicit. The tool does not infer treatment identity from an opaque count difference.
- Count baseline and ablation overall SNV TP, FP and FN, and fixed overlap-corrected ALT2 TP, FP and FN. Report baseline ALT2 under each evidence view separately, the number of cutoff removals, and exact lost truth alleles. The report has no fit or promotion verdict. The cutoff is defined by count two before correction and count below two after correction.
- A candidate key or truth call from the archived benchmark may inform diagnostics and verify implementation. It cannot enter training or supply an independent calibration run.
- Evidence reviews and calibration data readiness remain governed by the original label-admission, disjoint biological identity, and run-specific release contracts.

## Testing decisions

The final-VCF evaluation boundary is the seam, exercised through the companion CLI. Cover a truth miss in the denominator, a true call that the ablation drops, a false positive that the ablation drops, and missing or mismatched evidence with no published output. Replay the archived DNA and DNA+RNA attempts and reconcile the matched scoring frame with the prior archived counts.

## Out of scope

Applying the cutoff to production calls, editing cached production features, overriding existing label and release gates, and clinical inference.

## Further notes

Once an independent source is ready, fit only on the declared calibration frame. Stage no bulk data for a cross-study DNA/RNA pairing until its identity, assay, and disjointness requirements are documented.
