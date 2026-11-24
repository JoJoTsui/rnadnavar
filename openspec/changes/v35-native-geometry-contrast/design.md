# Design

Use the pinned 180-source Germline and Somatic frame already disjoint
by donor and allele from the regression panel. Do not select using
scores. The two tumor views require observed evidence for the same
allele in two single ALT fragments and in one concordant pair. The
shared non-ALT fragment background contributes ten accepted alignments
and the selected ALT observations contribute exactly two. The two
tumor views retain the same background and flanks. Verify the
observed fragment identities and reciprocal pair geometry with the
existing MQ/BQ20 extractor. Require identical native pre-cap counts
and exact high-quality usable/ALT counts. Hold the normal tensors,
normal pre-cap depth 10–19 and ALT one, RNA absence and reference fixed.
The observed ALT anchor alignments and their geometry change together. Both configurations remain
technical observations from the same source allele.

Publish all verified within-allele pairs for model testing. For
opt-in weak-label fit, additionally match Germline and Somatic sources
within donor at equal native tumor/normal depth and ALT counts and
equal HQ tumor usable/ALT reads. Include both geometries in each class
and tag every unmatched or failed source. Labels remain unset by
default. Run native feature and finite-gradient checks without
optimizer updates. Do not use SEQC2, FD or HG008.
