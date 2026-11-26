# Weak-label WES training supplement

This is a 44-sample supplement to the frozen training dataset. The 44
samples are canonical fit representatives after resolving linked sequencing
sources. The fit roster contains 50 linked source aliases across 44
disjoint groups and uses one representative per group. A row is one sample and one normalized GRCh38 allele, keyed by
sample ID, chromosome, one-based position, REF and ALT. The fit supplement
excludes chr1, chr21 and chr22 under the frozen split. Preserve the original
training and evaluation data when constructing the supplemented training arm.

## Label policy

Use the following order on each staged candidate.

1. Preserve the 22,161 previously accepted workflow-derived weak targets.
   These include 18,419 Germline, 3,733 Reference, and nine Somatic labels.
2. For candidates without a retained target, copy explicit native DeepSomatic
   `GERMLINE` to Germline and explicit `RefCall` to Reference through the
   exact normalized-allele join. This contributes 813,402 Germline and
   2,053,430 Reference labels. The native calls in this route are weak targets
   from the originating model and available sequencing evidence.
3. For remaining candidates, require a verified same-donor blood normal,
   prior balanced ALT and population evidence, an exact ALT-bearing
   constrained genotype with GQ ≥30 and DP ≥20, and no conflicting exact
   archived PASS assertion. This contributes 912 Germline labels. The
   [residual methods](residual-native-label-alternatives.md) specify the
   evidence, checks, and dispositions.
4. Otherwise leave the target null and retain the tensor in unlabeled staging.
   This applies to 931,487 candidates. The export contains no target from the
   frozen EvoSomatic checkpoint.

| Evidence source | Reference | Germline | Somatic | Total |
| --- | ---: | ---: | ---: | ---: |
| Retained workflow targets | 3,733 | 18,419 | 9 | 22,161 |
| Explicit native DeepSomatic calls | 2,053,430 | 813,402 | 0 | 2,866,832 |
| Matched blood-normal genotype | 0 | 912 | 0 | 912 |
| Total | 2,057,163 | 832,733 | 9 | 2,889,905 |

The released targets comprise 1,844,628 SNVs, 740,803 deletions, and
304,474 insertions. The Reference subset contains 1,157,767 SNVs,
668,838 deletions, and 230,558 insertions.

## FP-pattern representation

Join the released Reference and Germline labels to the stored paired Q20
evidence for their exact normalized variants. Assign SNVs to the same
paired Q20 fragment and normal-evidence cells as the SEQC2 LL benchmark.
Assign insertions and deletions by the primary spanning-haplotype profile.
An assessable pattern counts as represented with at least 20 exact
weak-negative examples across three canonical fit groups. The denominator
includes every FP proxy in the frozen matched-recall call set. This is a
representation metric for weak labels. The preregistered v3.5 admission
metric counts qualified supervised labels and continues to exclude this
weak-only release.

| SEQC2 LL FP pattern mass | DNA | DNA+RNA |
| --- | ---: | ---: |
| All variant kinds | 14,184 / 14,233 (99.66%) | 13,314 / 13,368 (99.60%) |
| SNVs | 13,416 / 13,432 (99.88%) | 12,608 / 12,622 (99.89%) |
| Indels | 768 / 801 (95.88%) | 706 / 746 (94.64%) |
| Insertions | 196 / 212 (92.45%) | 131 / 140 (93.57%) |
| Deletions | 572 / 589 (97.11%) | 575 / 606 (94.88%) |

Excluding evidence derived with provisional BAM indexes leaves SNV
representation unchanged and gives 767/801 (95.76%) for DNA indels
and 705/746 (94.50%) for DNA+RNA indels. In the full weak tally the
remaining benchmark mass is unassessable under the primary observer.
The existing secondary competing-haplotype audit describes a way to
investigate those cases. It does not produce qualified weak negatives.

The same FP-pattern numerators are reached by the **2,057,163 Reference
labels alone**, with or without provisional-index observations. For that
sensitivity check, the maximum and sum of the verified and provisional
group counts gave identical coverage at the three-group floor, so the
result does not depend on their exact union. This leaves the same indel
gaps after filtering to Reference only. Under the frozen denominator,
meeting 95% requires assessable patterns for at least six additional DNA
insertion FP proxies and two additional DNA+RNA insertion FP proxies.
Pooled DNA+RNA indels require at least three additional FP proxies.

The one-concordant-fragment SNV pattern with zero normal ALT is present
with both shallow and covered normals. There are 18,914 Reference
examples in the 1–19 normal-depth band and 9,339 in the 20-or-more band.
The depth bands describe the test stratum. They are not a hard admission
threshold. The measured pattern representation cannot estimate training
FP reduction. Compare the supplemented model with the frozen-data
baseline at matched recall and report SNV and indel results separately.
Retain adequate original Somatic examples in training because the
supplement is predominantly negative.

Coverage report SHA-256
`e3d289adb7da626779a65ec784afafbcbdce1f9ceaff2eb7c3969bff7ce30c6c`.
Label manifest SHA-256
`8e31728aed0851ced096368011e2329043c5ac5bc48012bf1ff5b4ee977f2160`.

Reference-only sensitivity SHA-256
`6aa36ff23bf5ef5436ab14d177dc5cad794e71624dc6276658764c7f593944e1`.

## Tensor preparation

Attach the label VCFs to the existing unlabeled stages with EvoSomatic
optimization revision `3aa8643c` in CPU ACP `sample-v1` mode. Attachment
checks the staged manifest, then reads the existing tensors by exact
normalized sample and allele. The per-sample builds checked each VCF and
index digest and reconciled output row and class counts for all 44
samples. A separate test assembled a 57,897-row real sample after moving
its cache to durable storage. The aggregate attachment receipt SHA-256 is
`6b01d50261f86bc5e2acd63c40757d81661bad98527a6e9bfe0dc67f64637564`.
The fit roster receipt SHA-256 is
`e95a152c74eca4cf613c7fee8def65e8ecc3a8752d1c464e0214375cd5a8b527`.

The cohort publication validates the durable tensors and builds shared
training indexes from those 44 sample stores. Require the cohort
`validation_receipt.json` to be COMPLETE and the train index to contain
2,889,905 sites. Require zero rows in both evaluation indexes before
consuming the cohort as a supplement.

The cohort publication completed with 44 distinct sample stores and
2,889,905 training rows. Independent readback verified the file digests
for the train, validation, and test indexes and counted 2,057,163
Reference, 832,733 Germline and nine Somatic rows in train. The
evaluation indexes contain zero rows.

Two remote validation partitions were interrupted when the original
optimization checkout disappeared. The surviving per-sample proofs were
reconciled by manifest checksum. Remaining checks completed from a
private archive of the same commit
`3aa8643c5fd7c41e93fd7d83b11dc981212d23d2`.

| Published artifact | SHA-256 |
| --- | --- |
| `cohort_manifest.json` | `4fd0ecc19a1bc9500a5ee5b08bff87e3531f3c716dca49221ca3dedff59f24ed` |
| `validation_receipt.json` | `a877e4f47f130974067ab86764e923586f9b8efd0ac3156804d8048a24da6b88` |
| `published-parallel.json` | `ee919015efbc96ec642cf3e126119f370bb48a37cf642f688f85f0bcad5888ca` |
