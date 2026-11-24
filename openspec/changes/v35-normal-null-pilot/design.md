# Design

Use the 10,894 exact cohort candidates previously nominated from workflow
intermediates. Match the original normal alignment and index to the
archived scoring receipt. Abstain on older indexes. Distinct normal BAM
paths are not proof of technical-replicate identity. Use a single
source library split by read group and query name, keeping every
alignment for a fragment in the same arm. The assignment uses a fixed
hash seed and stays constant across loci. Feed arm 0 as pseudo-tumor and
arm 1 as pseudo-normal with RNA absent. Never edit or rewrite inputs.

Freeze the donor split using a deterministic hash before scoring and
keep five eligible donors on the fit side and three held. For each
candidate report native pre-cap depths, ALT reads, frozen scores and
provenance. Evaluate the primary matched stratum of model Somatic,
pseudo-tumor depth 20–39, exactly two native focal ALT reads from
distinct fragments, and pseudo-normal depth at least 20 with zero
focal ALT. Compare other support profiles, namespaces and score
margins descriptively. A forced score conditional on the archived
alleles does not estimate variant nomination or genome-wide specificity.

The constructed comparison provides a potential non-Somatic weak
signal only within this experiment. It cannot adjudicate genotype or
label any original tumor. Promotion requires primary-profile hard
examples in multiple fit and held donors and coverage of the observed
cohort score-margin range. Weak targets, if qualified, must stay in a
separate donor-separated manifest. SEQC2 is outside this pilot and
remains evaluation-only. No production threshold or model change.
