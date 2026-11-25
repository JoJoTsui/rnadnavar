# 05 — Qualify the pilot runtime on fixed Phase 3 work

**What to build**

Exercise the existing EvoSomatic_Continuous optimization handoff on
bounded actual Phase 3 batches. Record the qualified runtime for use
across all scientific arms.

**Blocked by**

None.

**Status**

ready-for-agent

## Acceptance criteria

- [ ] Reuse the existing payload and compute changes in the dedicated
  checkout. Integrate and qualify the staged tree and materialized index
  through the actual trainer entry point without changing the sampler plan.
- [ ] Compare exact keys, logical batch order, feature arrays and source
  identity with the packed path. Verify the packed route for unsupported
  feature requests and detect partial or mismatched catalogs.
- [ ] Qualify legacy compilation and variable-length reads separately with
  prespecified numerical bounds and frozen decision parity. Record effective
  flags, checkpoint binding and restart behavior.
- [ ] Time staging, first batch, training, mining and evaluation. Record
  launch-to-exit wall time and hardware. Use a job-specific quota and server
  dry run before any remote execution.
- [ ] Publish a qualified runtime receipt, recording the packed fallback
  and the observed reason if the speedup fails qualification.
