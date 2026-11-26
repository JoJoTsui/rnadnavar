# Workflow-derived three-class supplementary labels

## Methods

Seq2Neo independent confirmation material was unavailable. The experimental supplement uses weak labels and retains the frozen training cohort and its split. Every selected record is one exact normalized GRCh38 allele within a canonical linked sample group. The candidate ledger comes from the verified 44-group fit-only feature freeze, with existing training alleles and held-out data excluded during staging. The implementation binds each exact VCF and index to the frozen candidate receipt and the corresponding completed tensor manifest.

The original Cohort 63 release used established Somatic precedence and a separated native negative nomination policy. We retained that precedence and produced an explicit versioned weak extension. The inputs are the frozen workflow archive, native DeepSomatic nominations, and read measurements derived from the existing DNA alignments. This extension does not attempt to reproduce the original native GQ, PL, total AD, or cross-caller checks from fields that were not available in the staged intake. In the new Reference route, a reported RefCall DP/ALT pair is screened for plausibility and cannot substitute for paired focal read observations. Somatic calls retained from the archive have no new independent support. [Original Cohort 63 methods](../../METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md)

| Class | Automatic weak-label rule |
| --- | --- |
| Somatic | Preserve the nine exact archived Somatic records that reconcile to the staged candidates. Their class precedence overrides weak negative routes. |
| Germline | Require an exact native DeepSomatic GERMLINE intake, verified staged evidence indices and a matched-blood proposal that passed the previous identity, tissue and genotype evidence screen. The latter uses paired templates, balanced normal ALT, two normal ALT orientations, exact tumor support and population allele evidence. Indels require spanning focal haplotypes. |
| Reference | Require clean REF-only evidence from both tumor and normal with at least 149 informative templates per role. Record a nested subset with 299 per role. Use a verified evidence index. Require archived NoConsensus, reject native Germline or conflicting Germline evidence, and reject inconsistent DP/ALT when native RefCall is present. Allow a missing native call when paired observations meet the depth and focal-evidence rule. |

The 149 and 299 counts correspond to ideal 2% and 1% upper bounds, respectively, for zero observed ALT at nominal one-sided 95% confidence per role. They assume independent informative templates and perfect allele observation. Both indel roles must show exact REF-only spanning evidence. Missing depth, observed focal ALT, competing or ambiguous support, and provisional evidence indices leave weak negatives masked. An ALT observed on a single credible tumor fragment cannot enter the Reference route. Some SEQC2 truth positives share that pattern. [SEQC2 challenge](seqc2-three-class-controls.md)

## Export result

| Weak target | SNVs | Deletions | Insertions | Total |
| --- | ---: | ---: | ---: | ---: |
| Germline | 17,559 | 528 | 332 | 18,419 |
| Reference | 3,320 | 178 | 235 | 3,733 |
| Somatic | 1 | 6 | 2 | 9 |
| Total | 20,880 | 712 | 569 | 22,161 |

The scan reconciled all 3,821,392 candidates across 44 staged groups. Seventeen groups yielded labels and 3,799,231 candidates remained unlabelled. There are 1,281 indels, including 1,273 weak negatives. The 299-template Reference subset contains 511 alleles, including six indels. A preliminary native RefCall and 60-template route produced 46 Reference SNVs and zero Reference indels. It motivated recording a separate paired-REF rule that covers both indel subtypes without admitting a focal-ALT observation. This choice preceded any model fit, and it did not optimize a benchmark score.

The separate pilot bundle contains indexed VCFs with standard class FILTERs, weak policy and route INFO fields, and a dedicated loader manifest with absolute paths. Export requires explicit opt-in. The existing model loader consumes the class FILTER, so keep the hash-bound receipt with every attached pilot or experiment and use a separate output location. The export round-tripped the exact key, FILTER and route of every selected row. The source receipt, annotated VCFs and loader manifest remain local. Receipt SHA-256 `366cbca00edff6b7c8ae175fc99ec9151bbf4fb73d4f5f749fa54d9ab4bc37ba`.

## Experimental interpretation

Call both the base and added labels workflow-derived weak supervision in the paper. The label test documents provenance and selection behavior. It supplies no estimate of biological label precision, 95% FP-pattern representation, or future FP reduction. The fixed first training comparison should keep the original positive sampling schedule and compare the frozen base with the weak supplement, recording exposure per class and per donor. The 511 stricter Reference alleles provide a sensitivity arm. Report SNV, deletion and insertion results and uncertainty at the predeclared recall operating point, using donor-disjoint splits. Treat the existing SEQC2 LL/IL as exposed development controls. [VarNet weak supervision](https://www.nature.com/articles/s41467-022-31765-8) [Label noise and audit](https://dspace.mit.edu/entities/publication/39b0f8e0-b673-42c6-99f6-0af829bef7f5)

The Germline route preferentially selects population-annotated balanced heterozygotes. The Reference route preferentially selects deeply covered, clean loci and contributes no Reference targets for the principal one-fragment pattern. Report enrichment and abstention alongside model outcomes, and keep that low-support pattern as a separate recall-protection stratum.

## Tensor attachment

Attached all 22,161 weak labels across 17 sample groups with EvoSomatic optimization revision `3aa8643c`. The packed weak-only cohort reconciles every sample and class against its VCF. Validation and test contain zero sites. One two-label sample used an indexed subset of two files from the previously verified 10,722-file stage. The subset retained the original stage hash and the exact source-group checksums. The standard attachment loader verified and loaded both labels from that subset. The aggregate verifier completed serially after a process-pool startup failure. The weak cohort receipt travels with this artifact. The frozen base was not merged or modified.

## Full candidate label ledger

The ledger contains one row per normalized sample–allele in each of the 44 staged sample groups. Its Parquet columns retain the archived workflow label, native caller FILTER and available counts, evidence-index status, weak target, and decision reason. Unresolved rows have a null weak target. The export reconciles all selected keys, class FILTERs, and routes to the previously published weak VCFs. Per-sample checksums and row counts are recorded in its manifest. The manifest SHA-256 is `54447a57b79a47e83c8ba5a9d7e1e15678f8d0e391894dd8518d05b71ddde5b5`.

Among the 3,799,231 unresolved rows, 813,402 carry raw native GERMLINE, 2,053,430 carry raw native RefCall, and 932,399 lack a selected native caller label. Those source nominations remain visible as evidence. Only the 22,161 admitted weak targets appear in the packed pilot input.
