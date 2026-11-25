# 03 — Verify the pilot dataset through the planner and consumer

**What to build**

Demonstrate that the real consumer can ingest the audited supplement and
that the planned visits support a matched-step experiment.

**Blocked by**

[02](02-publish-pilot-evidence-audit.md).

**Status**

ready-for-agent

## Acceptance criteria

- [ ] Measure planned visits by depth band, sample and project using the
  pinned recipe. Report steps, class exposure and Somatic revisits. Label
  hard-mining projections as simulations.
- [ ] Exercise the real labelled-VCF parser, cache writer and cache reader
  on a bounded diagnostic slice. Verify coordinate conversion, zero key
  collisions, anchor feature parity and recoverable weak-label provenance.
- [ ] Freeze the pilot sampling policies, intended matched negative
  exposure, exact schedule and meaningful exposure criteria in the
  handoff. Record the feasibility verdict and hold training on a
  shortfall or unresolved evidence.
- [ ] Verify output counts and hash-bound completeness and provide a receipt
  that the study runner can check before execution.
