# Design

Use the 62 accepted source-disjoint training rows. Assign equal total
weight to the four donors and equal weight to the two historical
classes within each donor. Each fit receives identical source keys,
targets, donor weights, and teacher anchors. Verify the original
DNA-only control against the frozen cache support and the archived
unperturbed logits from the same source. The treatment uses the
checksum-bound symmetric fragment views. The control uses those same
62 alleles without thinning.

Fit copies of the final linear layer for 20 full-batch SGD steps at
learning rate 0.001 and use the existing 0.5 centered-logit teacher
anchor objective. Restrict anchors to 315-release rows from fit donors
with training and held alleles excluded. Freeze the feature extractor,
checkpoint and fixed argmax. Do not fit or tune on the 38-view panel,
SEQC2 or other benchmarks.

Score both heads on the frozen 38-view regression panel and the
archived 129-view protected LL/IL panel. Count gains and losses among
individual baseline Somatic controls separately. To advance, the
treatment needs fewer held Germline Somatic miscalls than both
comparators, no paired losses on historical Somatic controls, and no
paired protected Somatic losses in any natural or stress arm.
This is a scoped research gate. Passing would not establish full-WES
false-positive or recall performance.
