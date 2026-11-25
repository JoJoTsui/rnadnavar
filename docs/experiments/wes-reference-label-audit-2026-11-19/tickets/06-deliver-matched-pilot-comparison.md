# 06 — Deliver the matched-step pilot comparison

**What to build**

Prepare and validate one reproducible pilot packet and produce the paired
performance and scaling report after the bounded run is released.

**Blocked by**

[03](03-verify-training-data-handoff.md),
[04](04-build-frozen-wes-scoring-gate.md), and
[05](05-qualify-pilot-runtime.md).

**Status**

ready-for-agent

## Acceptance criteria

- [ ] Validate all prerequisite receipts. Freeze the starting checkpoint,
  candidates, features, steps, optimizer schedule, seeds, modality and
  runtime within the approved run packet.
- [ ] Provide an anchors-only continuation control, an audited-negative
  arm and a matched negative-plus-positive arm. Demonstrate a dry run
  and refuse a held or infeasible packet.
- [ ] After the bounded training and evaluation release, collect actual
  stable-key visits and verify matched negative exposure between the two
  treatment arms before interpreting the comparison.
- [ ] Apply the frozen final-VCF scoring gate to each arm and the comparator.
  Require the same training arm to pass both modality-specific recall
  gates and achieve at least 20% fewer ALT2 FPs than the strongest eligible
  frozen comparator in both. Publish counts, paired allele changes, the
  outcome of every gate, and an explicit scale, hold, or inconclusive verdict.
