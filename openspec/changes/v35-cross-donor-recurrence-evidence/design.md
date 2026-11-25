## Decisions

Count other donors by exact allele and caller filter. Keep all aliases belonging to the origin donor outside its recurrence tally. Use the official pilot fit roster and omit held sources. Compare with both historical Somatic and weak Reference controls.

For selected loci, use a deterministic fixed panel of eight unrelated fit-sample normals, excluding the origin donor. Report Q20 coverage and ALT counts before interpreting recurrence. Keep targeted follow-up of other-donor Germline nominations separate from the fixed-panel observations. Recurrence in tumor VCFs and repeated evidence in normals carry different information. Common polymorphisms, locus context and capture differences can affect both. [Panel of normals method](https://gatk.broadinstitute.org/hc/en-us/articles/360035890631-Panel-of-Normals-PON) · [SEQC2 reproducibility](https://www.nature.com/articles/s41587-021-00994-5).

Observed recurrence nominates evidence and leaves the origin genotype uncertain. Treating these same-label or unknown examples as negatives can bias the model, especially when sampling toward high loss. Prefer a positive-source or independently supported technical label and retain real Somatic controls in each supported stratum. [Debiased contrastive learning](https://papers.neurips.cc/paper_files/paper/2020/hash/63c3ddcc7b23daa1e42dc41f9a44a873-Abstract.html).
