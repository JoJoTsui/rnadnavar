# Archive DNA evidence for the three-class confirmation panel

The audit reconciled both DNA roles for all 44 staged Seq2Neo sample groups and the 15 groups represented in the blinded panel against 1,178 public SRA records from the two frozen study snapshots. No group had a documented distinct library of the same BioSample with matching role. This scope covers the two available archive snapshots and leaves institutional specimen holdings unresolved. It attaches zero labels. [SRA metadata](https://www.ncbi.nlm.nih.gov/sra/docs/submitmeta/)

| Metadata lead | Staged 44 groups | Panel 15 groups |
| --- | ---: | ---: |
| Normal from a different BioSample with the same submitted subject | 2 | 0 |
| Tumor from a different BioSample with the same submitted subject | 26 | 10 |
| Distinct archive library of the same BioSample with matching role | 0 | 0 |

The ten tumor groups include six of the nine protected Somatic nominations. Across those protected cases, nine original–alternate BioSample pairs had matching body site and submitted subject. All nine used different submitted sample IDs and different repository specimen IDs. No pair supplied a collection date for both specimens or an explicit same-physical-sample link. Treat the records as inter-specimen recurrence leads until a repository crosswalk proves a common specimen. A negative alternate-tumor observation cannot exclude an allele in the original tumor. A same-donor positive can be biological corroboration with proper allele and normal evidence, and does not automatically establish the scope of the original tumor material. [BioSample submission guidance](https://www.ncbi.nlm.nih.gov/biosample/docs/submission/faq/) [BioSample attributes](https://ncbi.nlm.nih.gov/biosample/docs/attributes/)

## Class decisions

- Germline can use a different constitutional collection from the same donor once identity, genotype-grade exact evidence and biological context are established. The previously approved 4223 blood collection for 4228 corroborated exact ALT observations below the established genotype-grade rule. Additional normal leads still require tissue and exact-allele evidence.
- Reference requires callable evidence for the original tumor specimen and matched normal, or a verified focal artifact plus independently callable REF. Alternate tumors cannot supply this evidence when the specimen relation is unresolved.
- Somatic requires independent tumor DNA evidence for the relevant specimen and callable matched-normal exclusion. Prioritize the six protected nominations if the biospecimen repository supplies a same-specimen crosswalk. Retain the nine protected nominations in staging pending independent confirmation.

The read-duplicate screen requires identical archive read hash, spot count, and base count. It identified a duplicate-read lead in seven staged groups for each DNA role, counting role-specific sample groups. Keep linked donor and read-source components together for machine-learning splits so that recurrent reads cannot become apparent independent validation. Inspect tissue and specimen identity separately for biological eligibility. [SEQC2 independent-assay construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/) [Dataset-shift evaluation](https://proceedings.neurips.cc/paper/2019/hash/8558cb408c1d76621371888657d2eb1d-Abstract.html)

The census used the frozen GRCh38 panel and Python 3.10.12. Its SHA-256 is `8bd680c89a79b640372dda1fe75772a5bf64fef1805e5dbe9558b6f43e2b8382`. The aggregate BioSample receipt has SHA-256 `61c6b2a216b3d5a8366515a7b397b2575f07903a07f32cce099ea5136b71e5a1`. The controlled panel IDs and exact candidate alleles remain local.
