# 25. Compare native DeepSomatic on the frozen SEQC2 FD inputs

**Depends on** [22](22-compare-original-deepsomatic-with-cohort-cache.md)
and the existing native FD and LL evidence.

**Status** LL stage attribution complete. FD native and paired
candidate replays pending a verified worker.

- [ ] Pin the official matched-normal DeepSomatic v1.9 WES checkpoint,
  image digest, reference and the same normal and tumor BAMs that
  produced the frozen EvoSomatic FD calls. Bind identical truth tiers,
  callable territory and allele matcher. Preserve native pipeline
  defaults and all exact model-stage receipts.
- [ ] Reconcile candidate coverage, winning CNN class, VCF FILTER and
  final PASS for all 53 corrected-ALT2 HighConf truths and the
  full FD scored frame. Report all 13 shared EvoSomatic model misses.
  Report chr1 separately. Cover all SNVs and critical ALT/support
  strata, including measured normal and unavailable normal.
- [ ] Update [23](23-trace-fixed-candidate-encoders.md) using both the
  2.9% to 12% window and the sub-2.9% group. Freeze the same two
  caller observations per ALT stage where possible. Record allele
  counts before and after caller-specific filtering and realignment.
- [ ] Compare paired gains and losses against the frozen EvoSomatic
  head. Preserve the existing recalled HighConf calls and report
  whether the candidate change reaches the predeclared 20% additional
  corrected-ALT2 FP proxy target in each mode. Separate native
  DNA-only comparisons from EvoSomatic DNA+RNA.
- [ ] Write a technical decision for the next ablation. Retain the
  approved cohort, track both nomination and model-stage errors,
  and route any fit or generalization claim through the existing
  release and donor-exposure gates.

[Evidence and scope](../v3.5-deepsomatic-native-and-archive-review.md).
