## Why

The first-pass supplement needs a concrete per-alias completion ledger and a runtime check before a new training run can use it.

## What Changes

- Report the official 58-alias sample coverage and exact candidate state.
- Smoke-test the explicit weak label training path through the pinned EvoSomatic runtime.
- Replay available Somatic controls and fold loaders without publishing fitted weights.

## Capabilities

### New Capabilities

- `supplement-runtime-validation` records preparation counts and distinguishes control readiness from newly supported labels.

## Impact

Adds reproducible progress and test receipts. The frozen dataset and checkpoint remain read-only.
