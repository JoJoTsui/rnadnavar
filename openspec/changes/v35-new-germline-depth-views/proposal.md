## Why

Three verified weak Germline loci are absent from the earlier shallow-normal packet. They can test the normal observability failure mode without waiting for additional sample acquisition.

## What Changes

- Reuse the existing deterministic whole-fragment perturbation design on three loci.
- Export masked native feature views and explicit weak targets for shallow but observed normal coverage.
- Replay the features and verify one total opt-in weight per locus.

## Capabilities

### New Capabilities

- `new-germline-depth-views` extends the existing controlled assay to verified cohort loci.

## Impact

Adds exploratory views and leaves frozen inputs and checkpoint read-only.
