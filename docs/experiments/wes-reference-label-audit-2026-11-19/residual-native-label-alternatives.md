# Replacing the frozen EvoSomatic labels in the WES supplement

Retain the 22,161 accepted workflow weak labels and 2,866,832 accepted explicit
native DeepSomatic Germline and RefCall labels. Exclude all 932,399 frozen
EvoSomatic assignments, including 110,814 Somatic assignments, from the
replacement training set. The evidence audit did not write training targets.
The previously published pseudo-label output predates this decision.

## Full-cohort evidence audit

Use the original 44-sample tensor roster. Select ledger rows for which both the
workflow weak target and the native caller filter are missing. Match samples
and normalized one-based GRCh38 CHROM, POS, REF and ALT against the original
decomposed and normalized DeepSomatic VCFs. Verify per-sample VCF checksums
against the frozen roster. A matching position with a different allele cannot
transfer a class. An absent VCF record cannot establish a reference allele.

| Original DeepSomatic evidence | SNV | Deletion | Insertion | Total |
| --- | ---: | ---: | ---: | ---: |
| Exact PASS | 0 | 180 | 167 | 347 |
| Different allele at the same position | 26,136 | 42,564 | 18,628 | 87,328 |
| No record at that position | 258,772 | 335,054 | 250,898 | 844,724 |
| Total | 284,908 | 377,798 | 269,693 | 932,399 |

The original archive supplied zero additional exact GERMLINE or RefCall
records. Of the 347 PASS records, 54 have some exact normal ALT support. Two
met the exploratory screen of at least three concordant tumor ALT templates
and at least 29 clean normal REF templates. Both used provisional BAM indexes.
These results motivate reviewing the PASS calls before admitting Somatic
targets. The screen is a way to prioritize reviews with the same reads, and
its sensitivity for true low-VAF variants is unknown.

The same normalized-allele join found 2,079 prior balanced-normal proposals
across 11 samples. It found 7,885 candidates with at least 60 clean REF
templates in each DNA role and verified indexes. Another 11,869 with
provisional indexes have at least 149 clean REF templates in each role,
including 1,849 with at least 299 in each. These are opportunities to test
assay-scoped Reference labels. Reverify provisional indexes before using the
counts to assign targets. The depth grid measures detection sensitivity. It
does not establish absence across tissues or justify a general minimum-depth
rule for candidate selection. These queues can overlap.

## Archived Mutect2 and Strelka2 DNA calls

Apply the same exact-allele join to the normalized matched tumor/normal DNA
VCFs next to the DeepSomatic archive. All 44 samples had both sources.
The PASS union contained 8,347 residual alleles with no exact DeepSomatic
record. The union comprises 8,024 Mutect2-only, 320 Strelka2-only and three
called by both. It includes 8,059 SNVs, 194 deletions and 94 insertions.
Together with the 347 disjoint DeepSomatic PASS calls these form a queue of
8,694 candidate alleles for class-specific evidence checks. The predominance
of single-caller PASS means most of this queue lacks cross-caller agreement.
Retain the exact normal genotype and tumor evidence when resolving conflicts.

## Constrained matched-normal genotype pilot

Select residual candidates with prior balanced-normal support, excluding
targets that share an anchor in a sample. Use bcftools 1.25 constrained
genotyping from the normal BAM with minimum base and mapping quality 20 and
the default maximum input depth of 250. Admit only the exact normalized
allele with an ALT-bearing genotype, GQ at least 30 and reported DP at least
20 in this pilot.

| Sample | Normal tissue | Targets | Strong exact ALT genotype | SNV / indel |
| --- | --- | ---: | ---: | ---: |
| PRJNA298330_3995 | Unresolved | 729 | 723 | 710 / 13 |
| PRJNA298376_4252 | Peripheral blood lymphocytes | 237 | 207 | 78 / 129 |

Normalizing the 4252 output against the pinned GRCh38 FASTA recovered 102
equivalent indel representations. The other 30 emitted hom-reference with
no exact ALT. In 3995, five targets emitted hom-reference without exact ALT
and one exact ALT genotype was below the quality screen. No class was
assigned to those rows. The two pilots were selected on prior normal ALT
evidence, so their agreement rates do not estimate precision or yield for
the entire residual pool. The genotype caller and fragment screen reuse the
same reads. Documented blood provenance makes 4252 the relevant pilot for
the Germline route.

## Replacement routes

- **Germline.** Use an exact-allele genotype likelihood from the matched blood
  normal, checked against existing balanced-normal template evidence and the
  frozen donor fingerprint. A population allele can corroborate plausibility.
  The donor-level target depends on evidence from that donor.
- **Reference.** Evaluate explicit site-specific REF support in tumor and
  normal at an assay-defined detection limit, accounting for usable templates,
  indel haplotype span, and ambiguous observations. Calibrate the resulting
  weak-label error rate on low-VAF positives and difficult indels before
  adoption.
- **Somatic.** Start with the exact native PASS queue and any existing exact
  non-EvoSomatic caller evidence with matched-normal review. Use confirmatory
  checks on low-VAF positives and contradictory normal evidence before
  extending to new calls. A forced scorer is especially relevant for the
  candidates missing from the original caller output.

Available original DeepSomatic training examples were produced in training
mode. Their embedded classes follow input truth and callable intervals.
They cannot substitute for fresh class probabilities. The archived base
encoding has six image channels, while the official paired WES r1.9 model
uses seven. A compatible scoring probe must regenerate the matching input
channels and verify exact allele emission and mapping to the class.

The stock r1.9 somatic entry point has no proposed-variants option wired into
its sample options. The shared DeepVariant implementation has a candidate
importer. Verify an explicit somatic entry point for that importer at small
scale before scheduling a cohort run. Measure requested, emitted and scored
alleles separately, including non-emission and positive controls for SNVs and
indels. Use the existing SEQC2 LL/IL DeepSomatic results for benchmark
comparison. Keep those benchmark alleles out of supplement fitting and retain
donor-disjoint development and evaluation. A second caller on the same BAMs
gives algorithmic corroboration and shares sequencing artifacts with the
original workflow.

Sources

- [DeepSomatic paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11370364/)
- [r1.9 somatic entry point](https://github.com/google/deepvariant/blob/r1.9/deepvariant/make_examples_somatic.py)
- [r1.9 shared caller implementation](https://github.com/google/deepvariant/blob/r1.9/deepvariant/make_examples_core.py)

## Reproducibility

Scripts are `bin/audit_wes_residual_native.py` and
`bin/audit_wes_residual_read_support.py`. The native rejoin used bcftools
1.25/HTSlib 1.25. The read join reuses the staged Q20 SNV fragment and spanning
indel haplotype evidence. Each audit reconciled all 932,399 rows against the
frozen candidate ledger. The manifests bind the reference, source versions or
checksums, and per-sample records.

| Manifest | SHA-256 |
| --- | --- |
| `archive-audit/native-residual-audit.json` | `4634e287eefca9fe6167ce83b705330e7501b4548ec3ec2b7668df185e529979` |
| `read-opportunities.json` | `66f105d1ea12889d185017bd33d681ab58a7b23b25b6bb2a53739cbb4c305f76` |
| `normal-genotype-pilot/genotypes.tsv` | `d55e379eaf72257a4d7a4ed5530ef3f66b9a262b84f3e03337c741c80c834397` |
| `blood-normal-genotype.BOYwnbkg/genotypes-normalized.tsv` | `1e37debc5897cd4169bd11fb3a4aed330a5979bba695dfd02104f18f3f379948` |
| `alternate-dna-callers.json` | `c0bb09fd33af63026fed01692d344785ba692db9572c9c18e61676a4a5f837be` |
