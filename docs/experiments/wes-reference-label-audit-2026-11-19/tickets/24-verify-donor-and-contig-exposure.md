# 24. Verify donor and contig exposure for v3.5

**Blocked by** [22](22-compare-original-deepsomatic-with-cohort-cache.md), complete.

**Status** evidence available, checkpoint linkage pending

- [ ] Bind the approved contig sets, candidate policy and alias-to-donor map.
  Fail future fit preflight on intersections with effective held donors
  or contigs outside the explicitly approved train frame.
- [ ] Recover realized exposure and the input cache identities from the
  starting checkpoint and its run records. Check aliases linked to
  patient 3812 across training, development and assessment frames.
- [ ] If realized exposure cannot be proved, mark 3812 as potentially
  exposed and exclude it from any held-out claim for that checkpoint.
  Document exclusions and explain how they narrow the evaluation.
- [ ] Reconcile preserved legacy-cache counts separately from the frame
  eligible for new exposure. Keep both input identities reproducible.
