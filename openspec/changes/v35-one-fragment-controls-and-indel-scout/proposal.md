## Why

The one-fragment cohort disagreements lack verified labels and four have incomplete historical positive-control matches. The same workflow evidence can start a separate short-indel candidate lane.

## What Changes

- Verify the seven exact caller disagreements and leave unknown labels unset.
- Acquire and replay existing-read same-alias Somatic control features.
- Inventory normalized indel disagreements in a three-alias pilot.

## Capabilities

### New Capabilities

- `one-fragment-controls-and-indel-scout` records exact allele provenance, control coverage and scoped candidate counts.

## Impact

Adds test fixtures and candidate evidence. Source files and frozen training inputs remain read-only.
