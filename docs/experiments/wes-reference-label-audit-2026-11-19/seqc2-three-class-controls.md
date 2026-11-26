# SEQC2 WES controls for prioritizing three-class confirmation

The same prespecified sample of autosomal SEQC2 HighConf PASS somatic truth was observed in WES LL and IL. The draw was fixed by an allele hash, within tumor VAF and variant-kind strata. Selection included 193 SNVs, 192 deletions and 78 insertions before inspecting either WES library. Rates across the whole panel would include outside-capture and unobservable sites. Of the 463 selected alleles, 19 in LL and 49 in IL had usable observations in both DNA roles.

| WES library | One tumor ALT fragment and observed normal depth with zero focal ALT | Positive controls with REF-only observations in both samples |
| --- | --- | --- |
| LL | 0 SNVs, 2 deletions, 1 insertion | 4 SNVs, 5 deletions, 0 insertions |
| IL | 7 SNVs, 4 deletions, 1 insertion | 8 SNVs, 8 deletions, 1 insertion |

These are library-specific observations. The same truth allele can appear in both libraries. Neither library contained a sampled positive that had paired REF-only depth of at least 59 templates per role. Low depths and the number of eligible controls preclude a safety or negative precision claim. The one-fragment pattern and paired REF-only observations at unspecified depth can both occur at true Somatic alleles. Use them for candidate nomination and protect such lookalikes when deciding the route for Reference. [SEQC2 v1.2.1 reference](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/)

## Class confirmation and long-term use

- **Germline.** Use same-donor constitutional DNA at genotype-grade confidence. The only separately approved archive lead checked here was 4223 blood for 4228. Its full library independently corroborated 171 exact ALTs, including 71 with at least two ALT templates. None met the current genotype-grade decision. Keep the additional library bound to the existing donor identity. A second sequencing run can share a library, so identity matching and proof of independent molecules answer different questions. [4223 whole-library evidence](v3.5-supplement-method.md#whole-library-4223-confirmation) [SRA metadata](https://www.ncbi.nlm.nih.gov/sra/docs/submitmeta/)
- **Reference.** Use paired callable DNA at an experimentally verified detection limit, or identify a focal artifact and corroborate REF independently. An absent entry in a somatic truth VCF may still be Germline, at insufficient depth, or outside the benchmark's scope. The official HCC1395BL phased assembly is an available Germline control lead. A phased normal does not establish paired tumor REF. [Phased-normal study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9648002/) [GA4GH comparison](https://pubmed.ncbi.nlm.nih.gov/30858580/)
- **Somatic.** Require exact ALT in independently prepared DNA for the relevant tumor specimen, plus validated matched-normal exclusion. A different tumor collection from the same donor may differ in its clones. DeepSomatic's reference construction used evidence across technologies, including multiple technologies for added indels. [DeepSomatic methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11370364/)

Keep hard supervised targets for evidence-qualified labels. If only current reads are available, a separately identified weak-supervision experiment may assess utility with donor-disjoint truth controls. Correlated caller votes are weak evidence and an ML gain does not confirm a biological class. Freeze the decision rule and sample representative and boundary cases by donor and context before reporting class-specific error. [VarNet](https://www.nature.com/articles/s41467-022-31765-8) [Label-dependence assumptions](https://proceedings.mlr.press/v119/fu20a.html)

The current run did not change the frozen labels, attach targets, rerun DeepSomatic, or evaluate HG008 or FD.

The audit used GRCh38 assembly38, Python 3.10.12 and pysam 0.24.0. It recorded the archive-declared BAM MD5s and checked the truth file and index hashes. It did not rehash whole BAMs. The [audit receipt](/t9k/mnt/.codex/artifacts/wes-alt2/seqc2-class-controls.XKYSzb8W/report.v2.json) has SHA-256 `cb0dde561ec579d39e8d5b265af4ad7ffce194b72e05f7e53a480a45fe33bc54`.
