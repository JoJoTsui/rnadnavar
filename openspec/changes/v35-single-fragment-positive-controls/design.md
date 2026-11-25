# Design

Use the hash-bound approved release sidecar and train-pool manifest to
interpret historical labels. From each of the three aliquots, select
up to 48 exact autosomal Somatic SNVs by a fixed hash independent of
predictions. Require DNA consensus and at least two DNA caller supports.
Exclude all exact alleles in the prior cohort test, held cohort and
archived SEQC2 called frames.

For each locus retain one observed ALT mate pair or two observed
independent single ALT fragments. Preserve identical non-ALT focal
fragments, background fragments and normal tensors across arms.
Match both native depth vectors to the aliquot's natural disagreement.
Reconcile sample, exact count vector, high-quality fragment counts and
frozen prediction for every reloaded view. Rebuild the older 3942 DNA
indexes in scratch and recheck their hashes.

A historical source label is provenance for a technical control.
Derived views and the real disagreements keep their class targets
unset. Native prediction movement measures response to the selected
observed reads, with possible changes in quality and read context.
