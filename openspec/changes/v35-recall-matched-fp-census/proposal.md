## Why

The EvoSomatic training supplement needs to target the FP burden at a recall users are willing to accept. Existing LL SEQC2 data allows a comparison at DeepSomatic's recall on a shared canonical SNV truth set.

## What Changes

- Measure the frozen EvoSomatic scores at the shared LL recall target.
- Account for the canonical SNV evidence bins and quantify indels separately.
- Bind an acquisition manifest for the 63 cohort aliases to the current training and evaluation roles.

## Capabilities

### New Capabilities

- `recall-matched-fp-census` compares archived calls and scopes the training data acquisition.

## Impact

Adds reproducible preflight results and a candidate source manifest. Existing benchmark inputs and model checkpoints are read only.
