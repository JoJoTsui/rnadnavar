# Blinded Seq2Neo three-class confirmation panel

The pilot contains 469 exact alleles across 15 canonical sample groups, drawn from the staged 44. The nine fingerprinted groups with blood-normal metadata contribute the Germline and Reference-route candidates. Protected archived Somatic nominations were included across the full staged roster, including outside those nine groups.

| Nomination pool | Eligible | Selected |
| --- | ---: | ---: |
| Germline evidence proposals | 19,685 | 209 |
| Paired REF-only at ideal 1% sensitivity | 391 | 35 |
| One tumor ALT fragment and positive-depth REF-only normal | 20,062 | 216 |
| Protected archived Somatic nominations | 9 | 9 |

There are 180 SNVs, 150 deletions and 139 insertions. The one-fragment SNV pool requires one concordant ALT fragment with two tumor ALT reads, plus no normal ALT reads. Indels require evidence spanning the exact focal haplotype. The normal REF requirement in this pilot requires usable coverage. No universal normal-depth cutoff is applied to the one-fragment pool. The paired REF-only group separately uses an ideal one-sided 95% exclusion bound at 1% allele fraction in each DNA sample. This grouping is for assay validation.

The draw takes up to eight alleles per canonical sample, variant kind and nomination pool, with all protected cases included. Sampling priorities are deterministic. The private manifest records eligible counts including empty cells, source digests and exclusions. Use the standalone reviewer JSON with a separately authorized blinded binding to the assay specimens. Keep the operator manifest and answer key restricted. Reviewer output should capture exact support, callability, provenance, and an inconclusive outcome when appropriate before the key is opened.

The pilot answers whether a confirmation route works for these candidates and contexts. Estimate label error within representative sampled strata and account for donor and locus clustering before scaling. Maintain the fitted cohort split and use assay controls for transfer checks. Model confidence and shared-read calls can prioritize observations and do not establish biological truth. [Verification bias](https://pubmed.ncbi.nlm.nih.gov/6871349/) [STARD](https://pmc.ncbi.nlm.nih.gov/articles/PMC5128957/) [ML uncertainty under dataset shift](https://proceedings.neurips.cc/paper/2019/hash/8558cb408c1d76621371888657d2eb1d-Abstract.html)

The archive preflight verified one documented normal run, one library and one experiment per each of the nine blood-normal groups. The previously approved 4223 collection for 4228 remains a same-donor exception with exact ALT corroboration below the genotype-grade rule. The new frozen pilot attached zero supervised labels. It can be executed when independent paired DNA evidence or suitable specimen material becomes available. [Three-class confirmation routes](three-class-confirmation.md) [SEQC2 LL/IL challenge](seqc2-three-class-controls.md)

The receipt records GRCh38, reference SHA-256 `93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564`, exact input lineage and packet hashes. Operator manifest SHA-256 `1a45ae19e359ee2c7cf35030955c86a0de501e9caa60d3aa5a42a3df08d7a4a5`. Reviewer and operator artifacts remain in the private run directory.
