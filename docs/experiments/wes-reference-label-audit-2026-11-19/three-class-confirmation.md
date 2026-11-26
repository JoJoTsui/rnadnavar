# WES supplement label confirmation

The 44 canonical Seq2Neo training sample groups have 3,821,392 staged tensors and zero new supervised labels. The archive replay found 3,821,383 NoConsensus candidates and nine protected Somatic nominations. TGV and pysam agreed on exact allele observations at all 257 audited sites. Their agreement verifies technical replay of the same reads.

| Class | Confirmation route | Current evidence |
| --- | --- | --- |
| Germline | Verify a genotype-grade exact ALT in same-donor constitutional DNA. A matched-normal route also needs verified tissue and identity, applicable tumor-in-normal assessment, and calibrated exact-allele corroboration. | 23,414 proposals from 11 fingerprinted pairs, including 19,685 in nine with blood-normal metadata. Each of the nine archive-checked normals had one library and one run. |
| Reference | Verify callable REF in both DNA roles to a prespecified detection limit. For a focal ALT observed in the original reads, establish a focal artifact and independently corroborate REF. | 4,698 paired ideal zero-ALT opportunities at 1%, including 2,249 with verified index provenance. A separate artifact route is needed for one-fragment candidates. |
| Somatic | Confirm exact tumor DNA ALT in an independent library or orthogonal assay, with callable matched constitutional DNA excluding a germline genotype. | One SNV, six deletions and two insertions protected. In the separate archive preflight, 2,222 filtered PASS paired SNVs matched archived Somatic calls, including 185 with normal ALT. The RNA replication audit produced zero eligible positive anchors. |

For indels, use the same normalized focal allele and require spanning evidence for both haplotype anchors. RNA expression and caller agreement help prioritize a locus for follow-up. Shared reads cannot resolve systematic errors, and RNA ALT alone cannot establish the origin of a DNA allele.

## Reference audit across all 44 sample groups

| ALT limit | Ideal templates in each role | SNVs | Deletions | Insertions | Total | Index-verified |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5% | 598 | 120 | 0 | 0 | 120 | 15 |
| 1% | 299 | 4,651 | 25 | 22 | 4,698 | 2,249 |
| 2% | 149 | 32,398 | 1,569 | 1,536 | 35,503 | 15,749 |
| 5% | 59 | 150,120 | 19,335 | 14,057 | 183,512 | 68,244 |

Exact allele joins reconciled 2,128,896 SNVs, 1,118,407 deletions and 574,089 insertions and excluded all nine protected Somatic calls from the numerators. The nested bounds are one-sided 95% per role under ideal independent template sampling and perfect observation. Validate effective sensitivity in the actual capture and sequence context before use. Depth here describes an exclusion claim and does not impose a universal candidate intake floor.

## Validation before automatic label attachment

Use existing SEQC2 LL/IL for technical controls within the available validated regions. Include low-VAF positive SNVs and indels as well as callable REF controls. Preserve a disjoint evaluation set where available. Because two known SEQC2 positives already had weak DNA and RNA support, stress-test the focal-artifact route on true positive lookalikes. SEQC2 provides assay controls for this purpose. The Seq2Neo genotypes require same-donor evidence.

A verified second DNA library or stored paired DNA from the nine strongest sample groups would support one blinded targeted validation for all three classes. Include the nine archived nominations, Germline proposals, callable REF, one-fragment artifact candidates, and masked near misses across variant kinds and donors. Freeze the applicable contexts and permitted error before measuring. With zero errors, a 1% one-sided 95% planning bound takes 299 independent representative observations. Account for donor and locus clustering in reported uncertainty and validate indel contexts explicitly. An independent library addresses library-specific errors. An orthogonal technology or independent extraction can address additional common failure modes.

Once a route is validated, apply the same three-class resolver and attach admitted labels to the staged tensors. Keep unresolved rows masked. Evaluate FP change on a donor-disjoint paired training ablation at a frozen DeepSomatic recall operating point, including separate SNV and indel results. [GA4GH benchmarking](https://pubmed.ncbi.nlm.nih.gov/30858580/) [SEQC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/) [Snorkel](https://pmc.ncbi.nlm.nih.gov/articles/PMC5951191/) [Selective classification](https://papers.neurips.cc/paper/2017/hash/4a8423d5e91fda00bb7e46540e2b0cf1-Abstract.html)

## Reproducibility

Build GRCh38 GATK assembly38, Python 3.10.12, Polars 1.41.2, pysam 0.24.0. Frozen candidate manifest SHA-256 `4f74de421fb1d2f1ea28e12fd039c4f48717cfab03d6fa2ca97a34fca3fe3836`. Protected archive SHA-256 `c483ffff552ef4f6eaf476afbb9ad02294dc550a22d7cb9bedad5441bd89206b`. Reference report SHA-256 `1c861d3a5f1f81fd8cc3811bc04fbaadac208b208aa8ea2b95a2862513b21261`.
