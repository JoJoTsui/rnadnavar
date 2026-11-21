# Engineering qualification with available pilot inputs

The alternative qualifies a precisely bounded engineering workload. It removes the dependency on obtaining new biological labels before testing the optimization checkout. The existing WES study retains its original biological prerequisites.

| Question | Decision |
| --- | --- |
| What can qualify today? | An available, existing-label workload initialized from the published Round 4 checkpoint, exercising production model construction, collation, BF16 optimizer updates and restart on the optimization worktree. |
| Which inputs enter? | Read-only existing GRCh38 training examples from chr2–20 with verified label and sample provenance. Exclude the entire reserved patient group. Use no benchmark truth or unadjudicated lead alleles as training labels. |
| What is the alternate measurement? | Freeze a shard-local plan before optimization. Run four production-shaped batches of 247 records, leaving a fifth same-shaped batch out of the optimizer as a decision probe. Compare uninterrupted continuation with a restart after step two. |
| What must pass? | Strict checkpoint load, finite losses and logits, exact ordered keys and collated tensor hashes, actual parameter updates, and identical post-restart losses, final model state, optimizer state and decision probe. Preserve read, training, checkpoint and wall timing, and bind exact source bytes and environment. |
| How is a pass used? | It permits engineering rehearsals on that exact validated workload. It grants no full-phase runtime replacement, treatment release, scientific qualification of labels, or independent WES/RNA calibration. Use a separate receipt with no eligibility for G3. |
