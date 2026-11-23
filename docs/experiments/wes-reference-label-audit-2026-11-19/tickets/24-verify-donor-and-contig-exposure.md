# 24. Verify donor and contig exposure for v3.5

**Blocked by** [22](22-compare-original-deepsomatic-with-cohort-cache.md), complete.

**Status** Original training exposure confirmed for donor 3812 at the
152,131-step frozen checkpoint. The donor is ineligible for held-out
claims with this checkpoint.

- [x] Bind the approved pilot contigs and donor policy. The new exposure
  ledger uses chr2–chr20 and rejects all five reserved donors.
- [x] Match the frozen checkpoint to the best checkpoint of the original
  run by SHA-256. Bind the original launch cache to its training index
  and label checksums. The checkpoint's saved trainer state records two
  coverage visits for every one of 11,722,331 logical training rows.
- [x] Read the shard assignment for both training aliases of donor 3812.
  PRJNA298330_3812 accounts for 81,009 sites and 162,018 coverage visits.
  PRJNA298376_3812 accounts for 26,165 sites and 52,330 coverage visits.
  The corresponding hard-revisit counters record 27,972 and 20,531 visits.
  These counters measure the original optimizer exposure.
- [x] Keep historical index membership and new pilot eligibility
  separate. The prior 279 count concerned the exact approved-Somatic
  intersection. This receipt counts all logical sites and classes in
  the original realized training frame.

[Checkpoint and index exposure receipt](/t9k/mnt/.codex/artifacts/wes-alt2/v35-approved-exposure-jR9o1rRD/checkpoint-donor-exposure.json).
