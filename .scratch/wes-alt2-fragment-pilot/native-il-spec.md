# Native IL SEQC2 DNA-only Round 4 replay

## Problem statement

The 63-sample development panel had no false positives. The LL-tumor alternate-normal comparison implicated coverage but required a second matched-normal library. The native IL pair can test a single-normal intervention using existing files.

## Solution

Freeze a reference territory, all of its high-confidence truth SNVs and the covered LL challenge coordinates. Discover and score the fixed sites with the native pair and the published checkpoint. Replay a fixed, independently measured normal-evidence rule against the predictions.

## Implementation and verification

- Bind the published truth tiers, GRCh38 reference, scoring territory, source alignments and executable baseline. Validate sources and record ordered exact candidate identities across discovery, preparation, and prediction.
- Use the original round-four DNA model and caller contract. Keep caller scope bounded to fixed sites, report native no-call truth and every dropped allele. Reuse the existing exact-alignment recount helper.
- Use a matched fixed-score comparison. As an operator I want lower high-confidence-negative challenge call count with all observed truth calls retained. As a reviewer I want to see which truth sites were absent from discovery, uncalled by the model, or removed by the rule.
- Score variants at exact canonical SNV identity. Keep indels and non-SNV truth out of the endpoint and count non-high-confidence publisher truth as indeterminate. Verify against native inputs and test truth-to-prediction binding and missing evidence.
- Keep all sources read-only. Keep this result exploratory until the full native callable candidate stream and end-to-end publisher evaluator are exercised.

## Out of scope

Training, threshold fitting, clinical deployment, full-frame precision claims from sampled negatives and new datasets.
