# 23. Trace the same low-support alleles through both encoders

**Blocked by** [22](22-compare-original-deepsomatic-with-cohort-cache.md), complete.

**Status** Candidate and tensor feasibility complete for 22 GRCh38
alleles. Score comparison has its own representation gate.
[Verified results](../v3.5-fixed-candidate-encoder-results.md).

- [x] Bind exact sites, reference bases, paired DNA BAMs, the archive
  runtime and actual EvoSomatic model pre-cap support.
- [x] Verify the original DeepSomatic 1.9 release bundle and reconcile
  the 12 below-floor anchors and all 10 in-band matched anchors.
  The eligible pair pool contains zero pairs at or above 12%.
- [x] Reconcile native archive, WES floor and explicit import to exact
  candidates or tensor failures. Verify support under all specified
  fractions using the same read files.
- [x] Decide whether to start the expanded paired scoring diagnostic.
  Complete seven-channel WES parity and exact evidence binding before
  using the archived SEQC2 frames for a score comparison.
