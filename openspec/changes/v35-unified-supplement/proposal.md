# Unified v3.5 WES supplement

## Problem statement

The frozen Seq2Neo data do not explicitly represent many of EvoSomatic's identified error mechanisms. The 2.2 million SNV intake rows have masked targets, and indels account for a material fraction of WES false positives. The next supplementary release needs one reproducible selection and verification method covering both variant types.

## Solution

Qualify each candidate using native molecular evidence and fixed dataset provenance. Measure benchmark-weighted pattern coverage from the admitted set. Reserve capacity for insertions and deletions. Evaluate the effect on the same held-out truth and recall using nested supplement sizes.

## User stories

1. As a dataset author, I can reproduce the donor roster, allele deduplication, target decisions and reasons for abstention.
2. As a model researcher, I can see counts and coverage for SNVs, insertions and deletions by acquisition and admission stage.
3. As a reviewer, I can verify independent negative evidence, model feature identity and freeze integrity before release.
4. As a benchmark reader, I can distinguish supplement pattern representation from the observed effect of model training.

## Implementation and testing

Reuse the existing source-safe intake, native replay and frozen novelty gates. Add a coverage verifier over their qualified-output seam. Test CLI behavior with separate strata and holdouts. Replay a real existing packet and missing indel benchmark as a blocked-release control. Full extraction and training are separate tickets.
