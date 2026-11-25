# 101. Extract the first recall-matched multi-donor supplement slice

**Depends on** ticket 100.

- [x] Recheck the existing six-donor feature slice against frozen train, valid and test receipts and exact cache membership.
- [ ] Verify candidate source and biological allele identity and perform bounded alignment queries for a multi-donor slice across the prioritized SNV bins and normalized deletions and insertions. Reuse existing workflow DeepSomatic and ensemble intermediates first.
- [ ] Check exact allele and donor exclusion against frozen training data. Count nominated, label-supported, matched-control and unresolved examples by source, donor and evidence stratum.
- [ ] Export the eligible slice with the EvoSomatic optimization worktree feature contract. Keep weak or unresolved evidence in a separate export.
- [ ] Report the available positives and negatives by stratum. Use a paired frozen-data versus added-data comparison at a donor-set operating point and report LL counts at the 936-TP target when a training experiment is run.
