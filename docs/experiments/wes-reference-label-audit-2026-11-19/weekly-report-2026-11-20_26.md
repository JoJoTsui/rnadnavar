# Weekly report: WES 44-sample weak-label supplement and high-FP work

**Window:** Friday 2026-11-20 through Thursday 2026-11-26
**Status:** prepared and verified weak-label supplement; training not started
**Scope:** `rnadnavar` dataset design and intermediate-call selection, the
seq2neo v3.4 trial outputs, the `candidate_vcf` WES benchmark/gate work, the
prepared 44-sample cohort, and the `/t9k/mnt/.codex/artifacts/wes-alt2/`
artifacts.

---

## Executive summary

1. **The 44-sample weak-label supplement is prepared and verified.** It contains
   **2,889,905 training rows**: **2,057,163 Reference**, **832,733 Germline**,
   and **9 Somatic**. Both evaluation splits are empty. Training has not started.
2. **The two-million Reference subset meets 95% FP-pattern coverage overall and
   for SNVs, but not for all indels.** All variants: 99.66% DNA / 99.60%
   DNA+RNA. SNVs: 99.88% / 99.89%. Indels: 95.88% / 94.64%; insertions 92.45% /
   93.57%; deletions 97.11% / 94.88%. The 2,057,163 Reference labels alone reach
   the same measured numerators as the full weak-negative set.
3. **The supplement is predominantly negative and deliberately low-support.**
   The 44 canonical fit representatives contribute 2.89M rows from 3,324
   shards; rows per sample range 54,084-107,240 (median 60,917). Tumor DNA
   read support is 1-19 reads for 967,533 rows; normal DNA is 1-19 reads for
   794,318 rows; RNA is zero for 1,887,168 rows.
4. **The high-FP target is the ALT2/low-support regime.** Round 4 has
   948/15,983 DNA and 942/13,757 DNA+RNA SNV TP/FP; ALT2 precision is
   0.31%/0.36%. 89.2%/87.5% of FP rows have <=2 ALT reads, and 88.9% of ALT2
   DNA FPs have PSOM >=0.9. A score cutoff does not fix them.
5. **Two measured mechanisms dominate:** overlapping mates inflate the exported
   ALT2 bucket (82.0%/81.3% fall below two ALT after overlap correction), and
   normal coverage is inadequate at many residual sites (IL fallback removes
   34.7%/38.3% of corrected ALT2 FPs with no TP loss).
6. **The training data missed the FP regime.** Reference is constrained to
   `ALT=2, VAF<=5%, DP>=40`; the 5-12% band holds 56%/51% of ALT2 FPs and the
   >12% low-depth band another 42%/48%. The prepared supplement fills that gap
   with explicit native DeepSomatic RefCall/Germline weak labels.
7. **This is a weak-label release, not a new supervised truth set.** It retains
   22,161 previously accepted workflow targets, adds 2,866,832 explicit native
   DeepSomatic RefCall/Germline targets, and adds 912 matched blood-normal
   Germline targets. It excludes 932,399 frozen EvoSomatic assignments,
   including 110,814 Somatic assignments; 931,487 candidates remain unlabeled.

---

## 1. Week at a glance

| Date | Work |
|---|---|
| Fri 20 Nov | P0.1 trial: candidate coverage, native x `precap`, primary yield, gnomAD/COSMIC join, normal-sensitivity view, exposure design. v3.5 begins. |
| Sat 21 Nov | Five-sample extension (4060/4072); Round 4 overlap and normal-coverage replays; v3.5 revision 2; WES ALT2 pilot design/spec/tickets. |
| Mon 23 Nov | FD residual/tumor-geometry and score-separation protocols; no-change branch probe. |
| Tue 24 Nov | Approved ALT2 supplement; ALT2 exposure-test protocol; 611-row approved ALT2 training pool. |
| Wed 25 Nov | Source-safe/canonical/hard-disagreement/germline/five-group/all-44 packets; bulk-44 intake; indel/normal-evidence audit; dataset docs committed. |
| Thu 26 Nov | 44-sample weak-label tensor cohort assembled and verified; coverage measured; `8975c16` records the methods/verification. |

Committed in `rnadnavar` on 25 Nov: `4fb2363`, `61ab9c3`, `e3ddcf7`, `c768215`,
`f5dfd17`, `f860675`.
`candidate_vcf` benchmark/gate commits: `f577e597` through `06e90468` (21 Nov);
retirement/docs: `26857108`, `b494bc00`, `04ad90df` (26 Nov).
The prepared-cohort record is committed at `8975c16` in
`/t9k/mnt/.codex/worktrees/wes-alt2-rnadnavar` on branch
`integrate/wes-alt2-pilot`.

---

## 2. Prepared 44-sample weak-label supplement

### 2.1 Identity and scope

**Prepared cohort path**

```text
/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Pileup/results/seq2neo-wes-unlabeled-acp.IiLyfljk/germline-review.sOftOYc8/weak-label-pilot.HQIgqrXE/native-replacement.quItWbJL/replacement-run.g59CFFJE/attachment-44.WlkhVMOX/fast/validated-cohort-parallel
```

| Property | Value |
|---|---|
| Samples | 44 canonical fit representatives |
| Linked source aliases | 50 aliases across 44 disjoint groups |
| Rows | **2,889,905** |
| Shards | 3,324 |
| Splits | Train only |
| Train index | 2,889,905 sites |
| Validation / test | **0 rows each** |
| Split rule | test = chr1; valid = chr21, chr22; train = chr2-chr20 |
| Chromosomes present | chr2-chr20 only |
| Feature schema | `evosomatic_features_v7_repeat_rotation_aliases` |
| Pileup schema | `evosomatic_pileup34_v3_candidate_identity` |
| Dataset fingerprint | `8445b5e369d211bc821c58a5df1b3ce6a87f95f5578fde3969642ec6eea06be5` |

A row is one sample and one normalized GRCh38 allele, keyed by sample ID,
chromosome, one-based position, REF and ALT. The fit supplement excludes chr1,
chr21 and chr22 under the frozen split. The original training and evaluation
data must be preserved when constructing the supplemented training arm.

### 2.2 Class and variant composition

| Class | Rows | Share |
|---|---:|---:|
| Reference | **2,057,163** | 71.18% |
| Germline | **832,733** | 28.82% |
| Somatic | **9** | 0.0003% |
| **Total** | **2,889,905** | 100% |

Variant composition:

| Variant kind | All released targets | Reference subset |
|---|---:|---:|
| SNVs | 1,844,628 | 1,157,767 |
| Deletions | 740,803 | 668,838 |
| Insertions | 304,474 | 230,558 |

Per-sample row counts range from 54,084 to 107,240 (median 60,917; IQR
58,052-65,157):

| Statistic | Rows |
|---|---:|
| Minimum | 54,084 (PRJNA298376_4072) |
| Q1 | 58,052 |
| Median | 60,917 |
| Q3 | 65,157 |
| Maximum | 107,240 (PRJNA298330_3995) |

The cohort is not class-balanced across samples either:

| Class | Per-sample range | Notes |
|---|---:|---|
| Reference | 35,723-98,791 | Lowest in 4196, highest in 3995 |
| Germline | 8,449-28,312 | Lowest in 3995, highest in 4274 |
| Somatic | 0-2 | Nine labels across seven samples |

The five smallest samples are 4072 (54,084), 4160 (54,442), 4077 (55,656),
4071 (56,852) and 4196 (57,331). The five largest are 3995 (107,240),
3948 (106,717), 4007 (106,271), 3942 (93,990) and 3978 (92,115).

### 2.3 How the weak labels were prepared

The label policy is applied in this order on each staged candidate:

| Step | Rule | Reference | Germline | Somatic | Total |
|---|---|---:|---:|---:|---:|
| 1 | Preserve previously accepted workflow-derived weak targets | 3,733 | 18,419 | 9 | **22,161** |
| 2 | Copy explicit native DeepSomatic `RefCall` to Reference and `GERMLINE` to Germline through the exact normalized-allele join | 2,053,430 | 813,402 | 0 | **2,866,832** |
| 3 | Require a verified same-donor blood normal, prior balanced ALT and population evidence, exact ALT-bearing constrained genotype with GQ >=30 and DP >=20, and no conflicting archived PASS assertion | 0 | 912 | 0 | **912** |
| 4 | Otherwise leave the target null and retain the tensor in unlabeled staging | - | - | - | 931,487 unlabeled |
| | **Total released** | **2,057,163** | **832,733** | **9** | **2,889,905** |

Key points:

- The 9 Somatic labels are inherited workflow targets, not newly called somatic
  variants.
- The 2,866,832 explicit native DeepSomatic labels are weak targets from the
  originating model and available sequencing evidence; they are not independent
  biological truth.
- All 932,399 frozen EvoSomatic assignments — including 110,814 Somatic
  assignments — are excluded from the replacement training set. Of those, 912
  were recovered as Germline through the matched blood-normal route; 931,487
  remain unlabeled.
- The export contains no target from the frozen EvoSomatic checkpoint.
- The supplement is predominantly negative. Adequate original Somatic examples
  must be retained in training.

### 2.4 FP-pattern representation

The coverage metric joins released weak Reference/Germline labels to stored
paired Q20 evidence for their exact normalized variants. SNVs use the same
paired-fragment and normal-evidence cells as the SEQC2 LL benchmark; insertions
and deletions use the primary spanning-haplotype profile. An assessable pattern
counts as represented with at least 20 exact weak-negative examples across three
canonical fit groups. The denominator includes every FP proxy in the frozen
matched-recall call set.

| SEQC2 LL FP-pattern coverage | DNA | DNA+RNA |
|---|---:|---:|
| All variants | **14,184 / 14,233 (99.66%)** | **13,314 / 13,368 (99.60%)** |
| SNVs | **13,416 / 13,432 (99.88%)** | **12,608 / 12,622 (99.89%)** |
| Indels | **768 / 801 (95.88%)** | **706 / 746 (94.64%)** |
| Insertions | **196 / 212 (92.45%)** | **131 / 140 (93.57%)** |
| Deletions | **572 / 589 (97.11%)** | **575 / 606 (94.88%)** |

The same FP-pattern numerators are reached by the **2,057,163 Reference labels
alone**, with or without provisional-index observations. Excluding evidence
derived with provisional BAM indexes leaves SNV representation unchanged and
gives 767/801 (95.76%) for DNA indels and 705/746 (94.50%) for DNA+RNA indels.

**The 95% requirement is met overall and for SNVs; the full indel requirement is
not met.** Under the frozen denominator, meeting 95% requires assessable
patterns for at least six additional DNA insertion FP proxies and two additional
DNA+RNA insertion FP proxies. Pooled DNA+RNA indels require at least three
additional FP proxies.

The one-concordant-fragment SNV pattern with zero normal ALT is present with
both shallow and covered normals: **18,914 Reference examples in the 1-19
normal-read band** and **9,339 in the 20-or-more band**. These depth bands
describe the test stratum; they are not a hard admission threshold.

### 2.5 Read-count profile

Read counts are the number of read records used per modality, capped at 100;
they are not the same as VCF depth. They show how much evidence the tensors
carry.

| Reads used | Tumor DNA | Normal DNA | RNA |
|---|---:|---:|---:|
| 0 | 8,284 | 290,190 | 1,887,168 |
| 1-19 | 967,533 | 794,318 | 627,247 |
| 20-39 | 451,873 | 415,879 | 118,685 |
| 40-99 | 669,103 | 656,807 | 114,997 |
| 100+ | 793,112 | 732,711 | 141,808 |

Class-specific notes:

- **Reference:** 318,039 rows have tumor DNA 1-19 reads; 406,214 have 20-39;
  622,037 have 40-99; 707,116 have 100+. Normal DNA is 0 for 21,651 rows and
  1-19 for 410,492.
- **Germline:** 649,494 rows have tumor DNA 1-19 reads; 45,657 have 20-39;
  47,064 have 40-99; 85,991 have 100+. Normal DNA is 0 for 268,539 rows and
  1-19 for 383,825.
- **Somatic:** all nine rows have tumor DNA >=20 reads; normal DNA is >=20 for
  eight of nine; RNA is zero for six.

The low-support mass is the point of the supplement, but it also means the
model will see many weak negatives with little tumor or normal evidence.

### 2.6 Tensor preparation and verification

The label VCFs were attached to the existing unlabeled stages with EvoSomatic
optimization revision `3aa8643c` in CPU ACP `sample-v1` mode:

- Attachment checks the staged manifest, then reads existing tensors by exact
  normalized sample and allele.
- Per-sample builds checked each VCF and index digest and reconciled output row
  and class counts for all 44 samples.
- A separate test assembled a 57,897-row real sample after moving its cache to
  durable storage.
- Aggregate attachment receipt SHA-256:
  `6b01d50261f86bc5e2acd63c40757d81661bad98527a6e9bfe0dc67f64637564`.
- Fit-roster receipt SHA-256:
  `e95a152c74eca4cf613c7fee8def65e8ecc3a8752d1c464e0214375cd5a8b527`.

The cohort publication validates the durable tensors and builds shared training
indexes from the 44 sample stores. It requires the cohort
`validation_receipt.json` to be COMPLETE and the train index to contain
2,889,905 sites, and requires zero rows in both evaluation indexes.

| Published artifact | SHA-256 |
|---|---|
| `cohort_manifest.json` | `4fd0ecc19a1bc9500a5ee5b08bff87e3531f3c716dca49221ca3dedff59f24ed` |
| `validation_receipt.json` | `a877e4f47f130974067ab86764e923586f9b8efd0ac3156804d8048a24da6b88` |
| `published-parallel.json` | `ee919015efbc96ec642cf3e126119f370bb48a37cf642f688f85f0bcad5888ca` |

The coverage report SHA-256 is
`e3d289adb7da626779a65ec784afafbcbdce1f9ceaff2eb7c3969bff7ce30c6c`; the
label manifest SHA-256 is
`8e31728aed0851ced096368011e2329043c5ac5bc48012bf1ff5b4ee977f2160`; the
Reference-only sensitivity SHA-256 is
`6aa36ff23bf5ef5436ab14d177dc5cad794e71624dc6276658764c7f593944e1`.

**Verification caveat.** Two remote validation partitions were interrupted when
the original optimization checkout disappeared. The surviving per-sample proofs
were reconciled by manifest checksum. Remaining checks completed from a private
archive of the same commit
`3aa8643c5fd7c41e93fd7d83b11dc981212d23d2`.

### 2.7 Upstream packets and candidate queue

These are upstream artifacts, not the prepared 2.89M-row cohort.

Opt-in weak packets:

| Artifact | Rows | Weak Ref | Weak Germ | Samples / groups |
|---|---:|---:|---:|---:|
| Source-safe supplement | 33 | 27 | 6 | 3 linked source groups |
| Canonical census | 79 | 27 | 52 | 6 samples |
| Hard-disagreement mining | 80 | 28 | 52 | 6 samples |
| Germline canonical expansion | 133 | 28 | 105 | 9 samples |
| Five-group qualification | 232 | 28 | 204 | 9 samples |
| All-44 qualification | 310 | 38 | 272 | 12 samples |

Exposure and candidate artifacts:

| Artifact | Rows | Composition | Status |
|---|---:|---|---|
| Approved ALT2 supplement | 34 | 17 matched pairs: 17 Reference + 17 Somatic; 10 donors | 24 fit rows / 10 holdout |
| Approved ALT2 training pool | 611 | 611 Reference; 8 donors | 53 rows at DP20-39/VAF 5-12% |
| Official-58 candidate queue | 11,662 | Frozen predictions: 9,370 Reference, 1,724 Germline, 568 Somatic | 19 ALT2 reviews pending; 0 new labels |

The prepared cohort is built from the 44-sample durable tensors; the earlier
packets remain useful provenance and exposure-design evidence, but they are not
the final training supplement.

### 2.8 Duplicate sources and label status

- Seven alias pairs are alternate deposits of the same configured DNA/tumor-RNA
  streams. In the frozen cache, collapsing agreed shared train alleles removes
  about **3.06%** of indexed train rows. The 4096/4069 pair contributes 275,557
  of 358,817 shared train alleles. Of 83 train conflicts, 81 involve a Somatic
  target in one view.
- The 63 official aliases resolve to 55 known linked donor/source groups; the 58
  training aliases resolve to 51 groups. The 44-sample fit roster uses one
  representative per disjoint group.
- Patient 3812 appears in both training and reserved pools under different
  aliases; the split-aware audit excludes both training aliases.
- **No new supervised/truth labels** were admitted. The prepared cohort uses
  weak workflow/native labels; no frozen EvoSomatic checkpoint target was
  assigned.
- The 2.2M-row bulk-44 intake remains evidence-qualification material, not a
  label set.

---

## 3. This week's high-FP work

### 3.1 FP anatomy

Round 4 checkpoint `b20acafd...` (step 152,131), HCC1395 WES:

| Endpoint | DNA | DNA+RNA |
|---|---:|---:|
| SNV TP / FP | 948 / 15,983 | 942 / 13,757 |
| Exported ALT2 false positives | 14,107 | 11,891 |
| ALT2 FPs below 2 after mate-overlap correction | 11,567 (82.0%) | 9,667 (81.3%) |
| Corrected ALT2 TP / FP / FN (99 truth ALT2 alleles) | 73 / 852 / 26 | 72 / 802 / 27 |

ALT2 precision is **0.31%/0.36%**; ALT>=4 precision is ~44%. 89.2% of DNA and
87.5% of RNA FP rows have <=2 ALT reads. High PSOM does not help: 88.9% of ALT2
DNA FPs have PSOM >=0.9 and 78.8% >=0.99.

VAF/depth decomposition of the ALT2 FPs:

| ALT2 VAF band | DNA FP | RNA FP | Share of ALT2 FPs |
|---|---:|---:|---:|
| <=5% (DP >=40; training Reference regime) | 352 | 230 | 2.3% / 1.8% |
| **5-12% (DP 17-39; training blind spot)** | **8,494** | **6,479** | **56% / 51%** |
| >=12% (DP <=16; DeepSomatic candidate regime) | 6,355 | 6,077 | 42% / 48% |

The training Reference class is `ALT=2, VAF<=5%, DP>=40`; the in-house candidate
policy is `ALT>=2, VAF>=0`; DeepSomatic's training candidate caller requires
`ALT>=2, VAF>=12%`. The 5-12% band is neither Reference nor a DeepSomatic
candidate. This is a training-distribution gap, not a calibration problem.

### 3.2 Mechanisms

**Overlapping mates.** The archived replay binds 18,186 exact SNV alleles and all
1,149 truth SNVs. Most exported ALT2 FPs are two ALT records from one template.
Disabling overlap detection restores them to ALT2. In donor 3942, 9/16 sampled
primary-band dual-ALT2 candidates had two ALT mates from one template; donor
4007 had 0/16.

**Normal coverage.** A matched-normal rule (remove only if corrected tumor ALT=2
and normal has >=2 ALT at usable depth >=20) retained all TPs and removed 20
DNA / 12 DNA+RNA corrected ALT2 FPs (2.35%/1.50%). The SEQC2 IL fallback was
much stronger:

| Rule | DNA corrected ALT2 FP | DNA+RNA corrected ALT2 FP |
|---|---:|---:|
| Original | 852 | 802 |
| LL only | 832 | 790 |
| **LL + IL fallback** | **556** | **495** |
| LL + FD fallback | 755 | 717 |

IL fallback removed **296/852 (34.7%)** and **307/802 (38.3%)** corrected ALT2
FPs with all 948/942 SNV TPs retained. LL left 821/1,135 exact loci unassessed
at the fixed depth cutoff; IL flagged 373, FD 102, both 85. Normal-library
coverage is a real contributor, but not the whole explanation.

**Template and normal-evidence mechanism.** In the native IL panel, WGS found
concordant normal ALT support for 10/13 higher-support residual candidates and
0/26 matched truth controls. Nine of the ten had fewer than 20 normal
observations in the saved WES input. Restoring full WGS normal evidence moved
8 primary residuals to Germline but also moved 3 truth controls to Reference.
A post-hoc positive-normal + Germline-score rule flagged 8 primary + 1 secondary
residual and 0/26 controls, but was not qualified.

### 3.3 Interventions tested

| Intervention | Result | Decision |
|---|---|---|
| Score cutoff | Removes only 2.0%/2.6% of FPs; ALT2 FPs are high-confidence | Rejected |
| Hard ALT2 corrected-support cutoff | Removes 13,752/11,583 FPs but loses 20/21 truth TPs | Fails recall gate |
| Matched-normal >=2 ALT at DP>=20 | Removes 20/12 corrected ALT2 FPs; no TP loss | Useful, small |
| IL normal fallback | Removes 34.7%/38.3% corrected ALT2 FPs; no TP loss | Leads mechanism work |
| Existing-label A40 ablation | Control had zero FPs; all paired changes zero | Inconclusive |
| Unconstrained normal-depth replacement | Moved 5-9 residuals away, but full WGS lost 3 truth controls | Rejected as a rule |
| Four evidence heads | None met 20% all-SNV FP reduction | Not qualified |
| Constrained evidence head (post-hoc) | 53.6%/58.4% corrected ALT2 FP reduction; 0 called truth lost; all-SNV benefit smaller | Hypothesis only |

### 3.4 What the prepared supplement is for

The prepared supplement targets the ALT2/low-support regime directly:

- **2,057,163 Reference weak labels**, including **18,914** one-concordant-fragment
  SNV examples with zero normal ALT at 1-19 normal reads and **9,339** at 20+.
- **832,733 Germline weak labels** and **9 Somatic** labels to retain class
  context; the supplement is predominantly negative.
- The label routes use explicit native DeepSomatic calls plus matched
  blood-normal genotype evidence, not frozen EvoSomatic scores.
- FP-pattern representation is 99.66%/99.60% overall and 99.88%/99.89% for SNVs;
  the remaining gap is concentrated in insertions and DNA+RNA indels.

The intervention hypothesis remains: more matched weak-negative exposure in the
low-support ALT2 regime reduces ALT2 FPs without losing ALT2 or overall truth.
The prepared cohort can now support a matched-step training comparison, but the
FP reduction and recall retention are **outcomes to measure after training**.

### 3.5 What remains unproven

- **Training has not started.** The cohort is prepared and verified; no model
  fit, threshold, or benchmark evaluation was run on it.
- The 95% threshold is a **representation** metric, not a guarantee of FP
  reduction. The full indel requirement is still unmet.
- The supplement is weak-label and predominantly negative; it cannot establish
  biological truth or low-VAF positive sensitivity.
- The 44-sample cohort is not row- or class-balanced: per-sample rows range
  54,084-107,240 and the Reference fraction varies by sample.
- Two remote validation partitions completed from a private snapshot of
  `3aa8643c` after the original checkout disappeared; the surviving per-sample
  proofs were reconciled by manifest checksum.
- Independent WES truth with matched RNA is still needed for comparator fitting
  and recall-preservation confirmation.

---

## 4. `rnadnavar` intermediate-call selection

`<sample>/attempt001/native.vcf.gz` is produced by
`run_consensus_vcf.py --experimental-refined-native --experimental-three-class`.
It contains DeepSomatic `RefCall`/`GERMLINE` nominations before the three-class
gates; rejected records remain as `NoConsensus` with the rejection reason in
`CLASSIFICATION_RATIONALE`.

For 3942, the missing ALT2 Reference pool:

| Reason | ALT2 records | VAF 5-12% | VAF >12% |
|---|---:|---:|---:|
| `conflicting_native_reference_alt` | 34,440 | 33,296 | 0 |
| `insufficient_native_class_depth` | 8,711 | 3,052 | 5,538 |
| `insufficient_native_class_confidence` | 7,959 | 1,638 | 5,851 |
| **Total** | **51,110** | **37,986** | **11,389** |

This is the fastest way to cover the 5-12% and >12% bands without new mapping or
calling; all 66 samples have `native.vcf.gz`. But **RefCall is not automatically
Reference**. The working rules are:

- primary: native RefCall ALT2 eligibility plus `precap` tumor ALT=2, normal
  DP>=20 ALT=0, RNA ALT=0, gnomAD AF <=0.001, COSMIC recurrence <5;
- separate sensitivity: normal DP 1-19 ALT=0;
- exclude: normal ALT observed, RNA ALT observed, normal unavailable;
- RNA>=1 or caller support -> unlabeled/soft positive, not Reference;
- candidate membership is a separate flag/view; candidate absence is never
  Reference evidence.

The later RefCall workflow expansion found 768 exact candidates / 10,894 scored
rows, but only 18 exact raw-class joins and 740 "no candidate start". Its
decision was to evaluate label evidence before any fit, with zero targets.

---

## 5. Decisions and gates

| Item | State |
|---|---|
| G0.5 trial review | P0.1 accepted; v3.5 is the working design |
| P0.1 screen | Complete for five samples and three candidate streams |
| P0.2 exposure | Split-aware cap/concentration audit complete; actual planner/miner exposure open |
| P0.3 label-risk audit | Tooling and reviewed packets exist; zero weak negatives and zero matched positives admitted |
| P0.4 consumer | Diagnostic readers and existing-label A40 checks available; first real handoff held |
| Prepared 44-sample cohort | **Verified**; train 2,889,905 rows; evaluation splits empty |
| G1 full build | Held |
| G2 merge | Not started |
| G3 training | Not started |

The caps remain **20,000/sample** for `EVO_ALT2_5_12` and **10,000/sample** for
`EVO_ALT2_secondary`, as sample-balance maxima. `EVO_ALT2_ge12` is retired.
`normal_uninformative` remains a separate sensitivity view. The full build stays
input-stratified; no 58-sample candidate generation is authorized.

---

## 6. Next week priorities

1. Run the matched-step training comparison on the prepared supplement with a
   paired control and the frozen scoring gate; measure ALT2 FP reduction and
   ALT2/overall truth retention separately for DNA and DNA+RNA.
2. Close the insertion/indel coverage gaps: six additional DNA insertion FP
   proxies, two DNA+RNA insertion proxies, and three pooled DNA+RNA indel
   proxies.
3. Review the 19 native-ALT2 fragment-pending training-pool candidates and the
   88 evaluation-only counterparts; record affirmative evidence or leave them
   unresolved.
4. Finish P0.2 planner/miner exposure on admitted exact keys; freeze caps only
   after that check.
5. Complete P0.3 label-risk audit and P0.4 consumer merge dry run.
6. Obtain split-clean WES truth and matched RNA for comparator fitting and
   independent confirmation.

---

## Appendix: primary references

- `docs/experiments/wes-reference-label-audit-2026-11-19/dataset-preparation-v3.4.md`
- `.../dataset-preparation-v3.4-review.md`
- `.../dataset-preparation-v3.5.md`
- `.../wes-alt2-pilot-design.md`
- `.../wes-alt2-pilot-spec.md`
- `.../tickets/README.md`
- `.../frozen-duplicate-source-treatment.md`
- `/t9k/mnt/.codex/worktrees/wes-alt2-rnadnavar/docs/experiments/wes-reference-label-audit-2026-11-19/weak-label-training-supplement.md`
- `/t9k/mnt/.codex/worktrees/wes-alt2-rnadnavar/docs/experiments/wes-reference-label-audit-2026-11-19/residual-native-label-alternatives.md`
- `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_dataset_v3_4_trial_20261120/P01_CONCLUSION.md`
- `.../P01_CANDIDATE_COVERAGE.md`, `EXPOSURE_DESIGN.md`, `NORMAL_SENSITIVITY_VIEW.md`
- `candidate_vcf/docs/experiments/wes-cont58-s152131-2026-11-18/README.md`
- `candidate_vcf/docs/wes-alt2-scoring-gate.md`
- `/t9k/mnt/.codex/artifacts/wes-alt2/` — dated result artifacts.
- Prepared cohort path in §2.1; methods/verification commit `8975c16`.
