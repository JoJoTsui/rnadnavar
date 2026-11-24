# Design

Use the pinned five-donor split-normal packet. Hold donor 4060, which has
the most source loci. From the remaining donors, use frozen Somatic
views with nonzero tumor and normal depths, normal depth below 20 and a
coarse support match in the prior archive from a different donor and
allele. Give each donor equal total weight, split it among source loci
and divide each source weight across its selected orientations. Exact
keys from held cohort, held technical and protected SEQC2 panels must
stay outside fitting.

Copy the existing final linear layer. For both fits use the same 20
full-batch SGD updates at learning rate 0.001 and the same self-
distillation loss against the frozen distributions. The treatment adds
0.1 times the negative log probability of the union of Reference and
Germline. The original architecture, other tensors and call rule stay
fixed. Evaluate at frozen argmax. Keep real cohort disagreement labels
unset. Their class movement is descriptive.

Compare held technical and historical weak Germline errors against both
controls. Require no held historical Somatic loss and no protected
natural or stress Somatic loss before advancing a fitted head. A short
pilot establishes neither a full-WES error rate nor the performance of
an architecture-wide training run.

The retrospective pilot used the full archive for support-cell eligibility.
The sensitivity fit excludes all evaluation donors and alleles from that
support screen before optimization. Both fits use the same locked
evaluation identities, schedule and loss coefficients.
