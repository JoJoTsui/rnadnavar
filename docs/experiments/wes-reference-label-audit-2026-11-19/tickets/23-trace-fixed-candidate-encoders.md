# 23. Trace the same low-support alleles through both encoders

**Blocked by** [22](22-compare-original-deepsomatic-with-cohort-cache.md).

**Status** 12-allele input preflight complete. Original DeepSomatic 1.9 runtime pending.

- [x] Verify all twelve REF bases, generate indexed candidate VCFs,
  and bind input identities, original archive settings and the
  EvoSomatic optimization revision.
- [ ] Add the twelve 2.9–12% matched alleles and include controls
  from both sides of this band. Record candidate-stage evidence under
  logged archive settings and a WES-fraction-only change before replay
  with exact candidate import.
- [ ] Verify the DeepSomatic 1.9 worker runtime and its flags.
- [ ] Run the native and explicit-candidate arms in the
  [fixed-candidate spec](../v3.5-fixed-candidate-encoder-spec.md).
- [ ] Reconcile all twelve requests to exact allele output or
  stage-specific missing outcomes.
- [ ] Decide whether to freeze an expanded paired SEQC2 diagnostic
  from the observed feasibility.
