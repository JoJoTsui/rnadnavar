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

## Evidence-based replacement release

Every residual candidate received a disposition. A weak Germline target
required a passing frozen donor-pair fingerprint, documented peripheral
blood lymphocytes, existing exact-allele balanced-normal and population
evidence, and a constrained ALT-bearing genotype at GQ 30 or more and DP
20 or more. Resolve the normalized one-based GRCh38 allele after
decomposing the call while preserving missing nonfocal genotypes.
An exact archive PASS vetoes a Germline assignment pending review. A
genotype computed from the same reads corroborates read evidence with a
different algorithm. Both measurements still share sequencing artifacts.

The run verified the pinned reference SHA-256 and normal BAM/index
provenance. It used bcftools 1.25 with mapping quality 20, base quality 20,
and the default per-file maximum depth of 250. The prior rule includes
population AF ≥0.001, so the resulting new labels are enriched for
population-supported alleles and cannot establish the performance of
a rare-variant Germline rule.

| Residual disposition | Candidates |
| --- | ---: |
| Weak Germline target | 912 |
| Exact archive PASS awaits tumor/normal adjudication | 8,692 |
| Conflicting archive PASS and balanced normal evidence | 2 |
| Balanced normal evidence with undocumented normal tissue | 1,061 |
| No usable exact target genotype after replay and archive veto | 104 |
| No qualifying class evidence | 921,628 |
| Total | 932,399 |

Constrained normal genotyping requested 1,018 candidates across nine
verified blood-normal samples and returned 913 exact genotypes. The 912
admitted targets comprise 640 SNVs, 194 deletions, and 78 insertions. The
attachment manifest contains 2,889,905 targets across 44 samples, including
the 2,888,993 already accepted and zero targets from the frozen EvoSomatic
checkpoint. The existing tensor staging is the source of any subsequent
attachment, and the label VCFs omit the 931,487 unresolved rows.

The full 8,694-candidate archived PASS read cross-check found normal ALT
support at 148 candidates. Only 28 met the exploratory tumor ALT and
clean normal REF screen, with 10 based on previously verified indexes.
None of the three variants with both Mutect2 and Strelka2 PASS met that
screen. These observations support retaining the PASS queue and
distinguishing caller agreement from biological validation. No new Somatic
target was admitted from the queue.

The existing SEQC2 LL/IL controls contained 400 low-VAF control occurrences
in the below 5% and 5% to below 10% strata, with 32 paired-observable
occurrences. No occurrence crossed the existing clean REF rule at a 5%
detection limit. The observable subset is too small and repeats a single
tumor/normal pair across libraries. It cannot validate a lower
Reference depth criterion for the production supplement. No new Reference
target was admitted. Retain a fixed recall floor on the independent
benchmark comparison and analyze SNVs and indels separately before claiming
an FP improvement attributable to the training supplement.

The weak-supervision rule has an explicit abstention state. Combining
several calls from the same library as if they were independent would give
the errors shared by those calls too much weight. Additional exact-allele
scoring may expand coverage if validated on controls with adequate callability
and a held-out donor split. The current host has no pinned runnable
DeepSomatic environment, and its stock somatic entry point lacks a forced
allele input. Additional class assignments need new validated evidence or
an explicit decision to introduce a weaker experimental teacher.

Sources

- [DeepSomatic study and truth construction](https://www.nature.com/articles/s41587-025-02839-x)
- [Ratner et al., weak supervision with abstention and dependencies](https://pmc.ncbi.nlm.nih.gov/articles/PMC7075849/)

| Verified replacement output | SHA-256 |
| --- | --- |
| `evidence-verified/replay.json` | `b8aa4adf8a97fc234b7958b78011f55b935e3acd9d1c754144cc25bb05d1178b` |
| `labels-verified/replacement-receipt.json` | `fa1e14ce6679dea8687ee33c8b06b6e7d69e9515f9d1866361dcb38e9ed2d60b` |
| `labels-verified/replacement.samples.json` | `8e31728aed0851ced096368011e2329043c5ac5bc48012bf1ff5b4ee977f2160` |
| `pass-corroboration.json` | `c35caeb0db90ea14f6bd3502707a5b01a24acda614c9c58bdfcd453844231685` |
| `attachment-smoke.XCtSlLXw/cohort/validation_receipt.json` | `c424c44aa3e36917e42ecabd90ed614e5a282f67bfab9ad0505663a2f89e7dcd` |

The EvoSomatic optimization worktree at `3aa8643c` passed the sparse
attachment fixture and validated a real 60-row Germline attachment for
PRJNA298376_4203. The train index contained exactly 60 Germline rows and
the valid and test indexes were empty. All 133 published label and
ledger files matched their checksums. Cohort-wide tensor attachment and
model retraining were outside this verification.
