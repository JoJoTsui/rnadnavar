# Design

Use nine donors already assigned to the three shallow-normal Germline
folds. Allow only exact canonical SNVs on chr2–chr20, joined both to a
Somatic DNA-consensus release nomination with at least two DNA callers
and to class 2 in the frozen approved train index. Exclude rescue-only
rows, reserved donors, and normalized Germline control alleles. The
positive label is a historical weak target, with no independent genotype
claim. The review table's historical eligibility flag is separate from
release and cache authorization.

Screen before scoring. Require model-visible normal presence, normal
depth 1–19 and at least two tumor ALT reads for the natural panel.
Define common support cells from normal depth bands 1–9 and 10–19,
normal ALT counts 0, 1, and 2+, tumor depth bands 1–19, 20–39, and 40+,
and tumor ALT counts 2–3 or 4+. Report deficient cells and natural
Somatic availability at depth 10–19 and one normal ALT as a separate
protection stratum regardless of common-cell fit coverage. Check
observed deeper normal ALT as potential support for a controlled
bridge, without inventing ALT observations. Existing positive alleles
from the frozen train cache are resampling controls.

Use the accepted native model loader and record its baseline coverage.
Natural packed positives preserve their archival RNA input. Report RNA
mismatch from the DNA-only Germline features, with no balanced fit on
that mismatch. A later paired protocol may regenerate the same exact
positive alleles with RNA absent and must verify feature support
again. Advance to balanced fitting when all donor folds have fit and
held positives in shared support, and the depth 10–19, one-normal-ALT
stratum has positives across multiple usable donors. Otherwise
publish test-only controls and leave the official fit held. SEQC2
stays evaluation only.

## Observed-ALT bridge qualification

The score-blind census found one donor fold lacks natural positive
representation in the retained-ALT stratum. Before inspecting model
scores, extend the derived panel using only mapped tumor and normal
BAMs with current indexes or indexes independently rebuilt with
identical bytes. Verify original DNA pre-cap support against the cache.
Prioritize deeper weak Somatic controls with low normal ALT fraction,
moderate tumor support and no Germline allele overlap. In a subset of
normal fragments, retain one already observed ALT-bearing fragment and
exclude other observed focal ALT fragments. Score only measured
10–19 normal reads with one ALT, holding tumor tensors and reference
fixed. Keep natural positives and derived variants separately tagged.
This tests a controlled scenario rather than natural prevalence.

Keep the locked three donor folds. Advance only if both classes have
shared cells and each held fold has a positive retained-ALT observation.
Use equal total weight for the two classes, weight repeated views by
locus in each class, preserve the teacher anchor objective and the
20-step schedule. Check all heads against the frozen protected panel.
