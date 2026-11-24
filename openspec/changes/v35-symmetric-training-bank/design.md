# Design

Use the four permissible aliases with current indexes or independently
reproduced identical indexes. Exclude regression donors, normalized
alleles and previously reserved donors. Match canonical chr2–chr20
SNVs to the approved release and frozen train index. For Germline,
require AF at least 0.01 and full normal depth at least 35 with at
least eight ALT and ALT fraction 0.30–0.70. For Somatic, require
DNA consensus with at least two callers and no rescue promotion,
full normal depth at least 20 with measured ALT fraction above zero
and at most 0.12. Require original tumor depth at least 20 and ALT
at least four for both. Pick at most 24 per sample and class by a
fixed hash, independently of scores.

Replay original inputs and require DNA pre-cap parity. Apply the
same normal draw with one observed ALT and 12 focal fragments and
the same tumor draw with two distinct observed ALT fragments and
ten focal fragments, with no new reads. Use the prior fixed seeds
and target tumor reads 1–19 with ALT two or three and normal reads
10–19 with ALT one. Recount actual retained identities. Keep RNA
absent. Reconcile all successes and misses.

Match realized views by donor and exact native tumor/normal depth
and ALT counts. Choose one-to-one pairs by a fixed hash without
model predictions. Publish accepted pairs with opt-in historical
weak labels and separate default ignore targets. Preserve mismatch
and exclusion ledgers. Verify packed collation and finite training
loss/backpropagation in the optimization checkout without changing
weights. No model fit, SEQC2, FD or HG008 in this packaging task.

## Alignment-count-aware secondary draw

Preserve the completed 12-normal-fragment bank. On the same frozen
source frame, try a separate symmetric normal draw with ten focal
fragments and an anchor contributing exactly one native ALT
alignment. Use the same seed and rank the non-ALT fragments by hash.
If the selected fragments would contribute more than 19 accepted
normal alignments, choose the lowest alignment counts first with hash
ties. Retain the existing tumor draw and realized native support
gates. This change uses the primary source-support failures, with no
holdout labels or predictions in its choices. Package the recipes
separately because their source alleles and support draws can overlap.
