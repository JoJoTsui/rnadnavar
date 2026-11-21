# 02 — Publish the pilot evidence audit and eligible training views

**What to build**

Produce an auditable admission report and distinguish supported low-ALT
positives, admitted weak negatives, and unresolved candidates.

**Blocked by**

[01](01-replay-feasibility-inventory.md).

**Status**

ready-for-agent

## Acceptance criteria

- [ ] Freeze P0.3 evidence sources, admission criteria, sampling strata,
  and review procedure before adjudication.
- [ ] Record affirmative evidence by canonical allele for each admitted
  negative. Keep screening-only and ambiguous rows available for the audit.
- [ ] Verify independent support and assay/depth match for low-ALT
  positives. Report selected and near-miss audit outcomes and sampling
  probabilities. Require zero known-positive collisions and exclude
  development/confirmation and replicate leakage.
- [ ] Report qualifying rows and depth coverage by project and sample.
  If positive yield is insufficient, first consider one additional
  training-eligible WES sample and measure incremental coverage before
  further expansion. Keep any external WES view exploratory only.
- [ ] Demonstrate fail-closed behavior on unavailable evidence or a
  conflicting label. Publish receipts with versioned counts and hashes.
