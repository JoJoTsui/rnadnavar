# Matched technical replication of native IL residual SNVs

## Problem and solution

Several ALT observations need not be independent evidence. Compare native residuals and true-positive controls against the same-donor IL, FD and LL WES libraries before broadening a filter or training objective.

## Implementation decisions

- Freeze exact residual identities from the sealed native PASS VCF, benchmark truth tiers and paired report. Preserve all residual strata and match the primary ALT>2 subset to two unique native true positives. Choose minimum absolute difference in corrected tumor ALT count, then minimum absolute log depth ratio, then exact allele key. Restrict controls to corrected ALT>2. Report matching distances.
- Reuse the existing indexed template collector and provenance. Measure both roles in each of the three libraries. Bind all six BAMs through the verified manifest, actual index checksum plus sampled alignment provenance or complete alignment digest, GRCh38, the native receipt and the frozen plan before recording exact rows.
- Summarize primary dual replication as replicated, assessed without dual support, or unassessed. Record secondary normal, read geometry and between-library coverage. Use a separate score audit from the sealed native logits to record confidence margins where available, without training, score cutoffs, hypothesis tests that ignore matching, or vote-based labels.
- Verify all residuals and controls receive exactly six evidence rows. Count exact primary denominators and unassessed strata. Any decision requires the paired control results, including signs of depth/support mismatch. Report technical-library evidence, current challenge selection, and the independent validation still needed for a production change.

## Out of scope

Threshold fitting, relabeling, deployment, new data, whole-exome precision estimates and further training.
