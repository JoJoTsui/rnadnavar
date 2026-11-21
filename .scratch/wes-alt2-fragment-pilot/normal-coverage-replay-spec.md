# SEQC2 Round 4 normal-coverage replay

## Problem statement

The cohort ablation has no false-positive headroom. Round 4 still contains many false positives at two corrected tumor ALT observations, and the earlier matched-normal check implicated inadequate normal coverage.

## Solution

Expose a reproducible exact-allele counterfactual that compares the archived baseline, the LL-only rule and a fixed fallback to the fresh SEQC2 IL normal. Include the previously explored FD library as a technical comparison and report the two replicate patterns under LL undercoverage.

## User stories

1. As a benchmark operator, I want a fresh-library recount on a frozen frame so that I can test repeatability without tuning cutoffs against the result.
2. As a reviewer, I want absolute paired TP, FP and FN counts at both full-SNV and corrected-ALT2 boundaries, with rescued and lost exact calls, so that recall losses cannot be hidden by a changing denominator.
3. As a pipeline operator, I want missing or shallow evidence to remain unassessed, so that lack of normal coverage cannot remove a call.
4. As a study lead, I want a statement of same-donor reproducibility and external assay constraints, so that technical evidence is interpreted according to its scope.

## Implementation decisions

- Authenticate the established count tables, the exact evaluation artifacts, and the protocol attestation on the same GRCh38 frame. Verify one query or truth observation per canonical allele and complete normal-count joins on the 1,135-site union. Validate supported normal depths and ALT counts.
- Reuse the established indexed Q20/MQ20 BAQ overlap-corrected pileup for IL. Emit a bound exact-allele recount and a complete receipt. Read all archive and GIAB inputs without modifying them.
- Apply LL first. Use the alternate gate only when LL depth is under 20 or unavailable, and ALT count is at least two with depth at least 20 in the alternate. Provide per-arm baseline, LL only, LL with IL fallback and LL with FD fallback counts. For absent evidence, classification is unassessed and the archived call remains.
- Reconstruct full and ALT2 SNV confusion counts from the exact archived evaluator outcomes. Report exact removed TP and FP keys and unchanged truth denominators. Separate callable benchmark evidence from workflow-label agreement.
- Evaluate the prespecified result for each mode and require IL fallback to improve on LL-only FP counts in both modes without losing any original SNV true-positive call.

## Verification

Use behavioral fixtures with shallow, adequate, missing and contradictory evidence, an existing TP that would be removed, and a missed truth allele. Run the real archived comparison reading the local SEQC2 IL normal and both archived callsets. Confirm original baseline counts of 948/15,983 and 942/13,757 full-SNV TP/FP and 73/852 and 72/802 corrected-ALT2 TP/FP. Recompute exact output counts independently.

## Out of scope

Training, calibration, promotion, production filtering, new label admission and an independent WES/RNA transfer claim.
