## Decisions

Use exact normalized alleles for caller joins. The callers use overlapping read evidence, and their annotations have different filters and state semantics. Keep low-support conflicts unresolved without additional evidence. [SEQC2 cross-protocol benchmarking](https://www.nature.com/articles/s41587-021-00994-5).

Select historical DNA consensus Somatic SNVs from the same alias. Match tumor ALT count and normal ALT count first, prefer exact native count vectors, and rank approximate controls by the sum of separate absolute tumor and normal depth differences. Verify concordant ALT fragment geometry on the original alignments and keep the closer earlier controls when found. A covered positive control provides a distribution check while avoiding a shortcut based on fragment support. [Hidden stratification](https://pmc.ncbi.nlm.nih.gov/articles/PMC7665161/).

Start indels from exact normalized tuple overlaps in existing caller outputs. Track deletion, insertion and complex length changes separately. Establish local-haplotype evidence and exact frozen-corpus exclusion before label admission. Evaluate improvement at the 936/1,149 LL SNV recall target and report indel results separately.
