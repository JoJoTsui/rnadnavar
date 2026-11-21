# Native IL residual SNV evidence review

| Question | Decision |
| --- | --- |
| What failed to transfer? | Additional normal coverage helped substantially on LL calls, but the native IL single-normal rule removed one of 24 panel FP proxies. The residual contains 13 corrected tumor ALT>2, five ALT2 and five ALT<2. |
| What does an ALT count measure? | A read observation depends on templates, alignment, mapping and library preparation. Technical replication tests whether an exact allele is observed under different library and coverage conditions. Shared support can also reflect a shared alignment artifact or a normal allele. |
| What is the comparison frame? | Use all 23 residual exact alleles. For the primary 13 ALT>2 sites, select two distinct high-confidence native called truth controls per site, deterministically matched by corrected IL tumor ALT count, then by relative depth. Do not use FD or LL outcomes in matching. |
| How do we test? | Count distinct concordant ALT templates independently in IL, FD and LL tumors and normals, with the existing Q20/MQ20 proper-pair and flag policy. The geometry collector uses raw base quality. Keep the previous BAQ-corrected counts as a distinct measurement used for matching and strata. |
| What is the primary signature? | At least two nonconflicting ALT templates in each of FD and LL tumor, each with at least 20 usable templates. If either alternate tumor is below 20, report joint replication unassessed. Report matched controls, depth and observed support for each library. Lack of replication is assay evidence and can coexist with a real low-VAF mutation. |
| Which mechanisms remain possible? | Separately record any adequately covered normal with two nonconflicting ALT templates, and IL terminal, soft-clipped, strand and mate-conflict geometry. These are descriptive flags and can overlap. |
| How does this affect the model? | Prefer evidence measurements and group-aware evaluation first. Keep all established calls and reserved samples intact. A future learned or selective component needs explicit deferral, group-separated calibration, risk–coverage reporting, and a full callable evaluation of retained recall. |
