# Choosing an orthogonal confirmation route for the supplement

A training label states the biological class of an exact allele in a specific donor and specimen. Coverage, consensus calls and model scores answer separate questions. SEQC2 can distinguish effects of sequencing technology and coverage within a public donor. Seq2Neo labels still require defensible evidence from the applicable material.

| Class | First option | Alternative and scope |
| --- | --- | --- |
| Germline | Recover an independent constitutional collection and a genotype-grade exact allele result. Prioritize verified blood-normal proposals. | A targeted genotype assay on available constitutional DNA can check the exact allele. Review tumor admixture, blood-restricted mosaicism and indel haplotype where applicable. |
| Reference | Test both DNA roles from the original specimen using a validated detection limit. For one-fragment cases, trace the reported ALT to a focal artifact and seek independently callable REF evidence. | A calibrated new library with molecule-level error correction and matched low-VAF positive controls can test absence and reduce shared sequencing artifacts. Use independent long reads or another validated locus-specific assay when repeat or alignment context makes the short-read haplotype unresolved. |
| Somatic | Verify exact ALT in independently prepared DNA from the relevant tumor specimen, and exclude a constitutional genotype in callable matched normal. | Use a validated targeted assay for selected simple alleles. Use spanning long reads when allelic representation is ambiguous. An alternate tumor from the same donor can establish recurrence under its own specimen scope. |

Targeted molecule consensus or allele-specific testing improves the evidence only after the assay's limits, contamination and allele dropout are understood. TGV, read splitting and different callers can find evidence-processing errors. They reuse the original molecules. DeepSomatic's benchmark construction uses observations across platforms and callable intervals. [Duplex sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC3437896/) [SEQC2 orthogonal validation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/) [DeepSomatic methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11370364/)

If the only inputs are the current reads, preserve the official labels and keep any weak-label ablation explicitly separate. Score its value using donor-disjoint comparisons with recall fixed before validation, label-stratum coverage, and separate SNV and indel reporting. Such gains can support an ML decision. They do not validate the biological class of an individual candidate. [VarNet](https://www.nature.com/articles/s41467-022-31765-8)

## Local cross-technology evidence

The C2 pilot uses HCC1395/HCC1395BL Illumina WGS and PacBio HiFi aligned to GRCh38. It samples chr1 positions within the published SEQC2 exome regions. Somatic positives come from the SEQC2 HighConf PASS data. Germline candidates come from the Illumina normal and are therefore discovery-conditioned for that platform. Reference challenges are synthetic focal alternatives at selected reference positions, including SNVs, deletions and insertions. Negative observations are evaluated at separate idealized per-role bounds rather than presumed to be truth.

The short-read path preserves the existing trusted-template observer. For this pilot, long reads use distinct nonsecondary alignments without a paired-end constraint. The indel check uses eight-base flanks and is exploratory for repeat-shifted contexts. Boundaries, platform and specimen role are verified. Whole BAM payloads are not rehashed.

| Control | Cross-technology observation |
| --- | --- |
| 20 Illumina normal SNV nominations | All 20 had at least three exact ALT observations in each normal assay. The discovery window yielded no exome-overlap Germline indel controls. |
| 24 published Somatic SNVs and 5 deletions | Exact tumor ALT was observed in both assays for 23 SNVs and all 5 deletions. At the ideal 10% normal exclusion bound, 21 SNVs and zero deletions also had REF-only normal observations in both assays. At the ideal 5% bound, one SNV met that joint condition. No eligible Somatic insertion was drawn. |
| 72 hypothetical Reference challenges | 18 SNVs, 7 deletions, and 7 insertions had joint paired REF-only evidence at the ideal 10% bound. Zero reached the ideal 5% bound in all four roles. |

The normal discovery used `bcftools mpileup -r chr1:155000000-155150000 -q 20 -Q 20` on the public IL WGS normal, followed by diploid variant calling and GRCh38 normalization. The breadth and depth of these controls do not establish class precision or effective detection limits for Seq2Neo. The few deletion controls show directly that detecting tumor ALT and excluding normal ALT can have very different coverage requirements.

The reviewed public report uses GRCh38 and pysam 0.24.0. The report SHA-256 is `1342e888f502c630d83227529caa6c4534205316631bb66b87404ce254eced2a`. It includes panel, truth-file and BAM index digests. The software attached zero labels.
