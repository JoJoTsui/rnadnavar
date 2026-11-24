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
