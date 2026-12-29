# Seq2Neo v3 for paired DNA and RNA experiments

**Use the shared v3 labels with CASTLE for paired development experiments.** Keep CASTLE alone and CASTLE with v2 as controls. Use the RNA-assisted labels only in a separate experiment. Seq2Neo alone still produced more false positives than CASTLE at the same true-positive count in all nine historical DNA comparisons. Keep formal fitting and calibration on hold.

## Which manifest to use

The catalog is `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets`. Open `training/seq2neo-mixed-hq-v3/INDEX.json`. Resolve each manifest, VCF, BED and tabix path under that version. All counts are donor-allele observations on GRCh38, training chromosomes 2 through 20. The 29 original training donors keep their five folds. Keep all views of a donor together. The seven report-only donors remain outside selection and fitting. The v5 package and v2 are unchanged.

| Label set | Germline retained | Somatic retained | Germline held | Somatic held |
| --- | ---: | ---: | ---: | ---: |
| Original v5 positives | 607,973 | 9,116 | 0 | 0 |
| v2 | 498,142 | 4,383 | 109,831 | 4,733 |
| **Shared v3** | **564,771** | **4,584** | **43,202** | **4,532** |
| RNA-assisted v3 | 564,791 | 4,614 | 43,182 | 4,502 |

- **`seq2neo/train.json`** selects on DNA alone. Use the same labels in both the DNA-only control and the paired DNA plus RNA arm. It retains 92.89% of the original Germline and 50.29% of the original Somatic observations. All v2 positives remain. New Germline includes 62,296 SNVs and 4,333 indels. New Somatic includes 189 SNVs and 12 indels.
- **`seq2neo/train.rna-assisted.json`** contains the entire shared set plus 20 Germline (19 SNVs, one indel) and 30 Somatic SNVs. These 50 additions required RNA for selection. Never pool the manifests or use RNA-selected truth to measure how much RNA helps. Evaluate both against independent labels.
- Each manifest has one BGZF VCF per donor and a tabix index. Retained variant lines match the original exactly. Samples carry the original alignment pointers. For a DNA-only control, omit RNA features even though the donor has an RNA alignment. Use `arm` and `requires_rna_selection` to distinguish the manifests.
- Each `withheld_bed` blocks unknown observations across all repeat-equivalent placements. These spans cover 165,667 donor bases for shared and 165,609 for assisted. The `reference_exclusion_bed` covers **all** original positives, including retained labels, over 909,923 donor bases. Apply it only to future negative supervision. BED coordinates are zero-based and half-open. VCF POS is one-based. Check the whole allele span.
- **No new candidate sites, Reference labels, negatives or feature tensors are supplied.** A missing or held allele remains unknown. The training hold in the source remains in force. The release specifies `retrospective_development`, `formal_fit_authorized=false` and `calibration=HOLD`.

## How caller evidence changed the decision

The source used three callers. The SNV rule could accept a DeepSomatic PASS without a second PASS. Of 9,116 Somatic labels, 9,039 came through the original DNA decision and 77 through RNA rescue. The table counts normalized DNA PASS matches at each exact allele among DeepSomatic, Mutect2 and Strelka. The RNA column counts only the additions to shared. HQ means high quality.

| DNA PASS votes | Original Somatic | ≥3 HQ tumor ALT templates | Shared | RNA additions | Held by both |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 4,575 | 4,570 | 3,730 | 1 | 844 |
| 2 | 1,501 | 1,438 | 846 | 26 | 629 |
| 1 | 3,017 | 1,603 | 8 | 3 | 3,006 |
| 0 | 23 | 11 | 0 | 0 | 23 |

**Tumor support was strong in 99.89% of triple-vote calls by this count.** Of the 844 withheld triple-vote labels, 714 first failed the matched-normal test, 63 lacked local sequence or fragment support and 27 lacked orientation evidence. The remaining 40 failed other checks. These tests can withhold real variants. Among 3,017 single-vote labels, 2,959 had only DeepSomatic PASS. Only 299 of the 3,017 passed a basic tumor and normal screen. It requires at least ten HQ tumor templates, two HQ tumor ALT templates, two distinct fragment spans and 20 HQ normal templates. It allows at most one normal focal ALT and zero HQ or mixed normal ALT. Further single-vote safeguards retained eight in shared and three more with RNA.

### Frozen rule for additions

The protocol was fixed on training evidence before the new benchmark replays. The earlier SEQC2 studies were already known. There was no retention quota. All new rows must come from the v5 primary positives, retain the original class and pass capture, non-overlap and repeat checks. HQ requires mapping quality at least 30 and base quality at least 20. Count overlapping mates once. Distinct fragment spans approximate independence. An exact local match requires the ALT and the indicated number of reference bases on **each** side.

- **Both classes** need at least ten HQ tumor templates, two HQ tumor ALT templates and two distinct ALT fragment spans. Bound the fraction of competing and mixed ALT templates in both DNA libraries. The rule can accept strong local matches even when a full read contains another edit.
- **Shared Somatic** requires a pre-rescue DNA decision, compatible native DeepSomatic depth and status, two exact matches at both three and eight bases, two distinct unclipped supporting spans and both tumor orientations. Require at least 20 HQ normal templates, zero HQ or mixed normal ALT and zero exact HQ normal matches. A single lower-quality normal ALT can pass only at sufficient depth and tumor enrichment. Of 4,584 retained, 74 have this trace. The stricter single-vote rule requires DeepSomatic PASS, at least four HQ tumor ALT, two clean ALT and three exact eight-base ALT templates, both unclipped orientations and no competing or mixed templates or normal focal ALT.
- **Shared Germline** requires native GERMLINE and GQ ≥30, at least 12 HQ normal templates, four HQ normal ALT, normal ALT fraction ≥15%, three HQ tumor ALT, both tumor orientations and local support in both DNA libraries. Normal evidence remains essential. DNA recovery includes ordinary low-expression variants.
- **RNA-assisted additions** require at least two HQ RNA ALT templates with exact eight-base flanks. Stronger routes require three, at least ten HQ RNA templates and ALT fraction ≥10%. These routes can resolve a previous RNA rescue, a missing tumor orientation or limited tumor evidence for Germline. They cannot replace the matched normal or the two DNA fragment spans.

The exact native DP, AD, fraction, clipping, orientation, trace and conflict tests are in `operations/seq2neo-mixed-hq-v3_checks/PROTOCOL.md` and `scripts/seq2neo_v3.py`. Germline uses a separate path from the Somatic vote count.

## What v3 recovered and what it missed

V2 withheld 4,733 Somatic observations. The 201 shared recoveries and 30 RNA-dependent recoveries address specific losses in the earlier selection. These groups overlap.

| Previously held Somatic evidence | Reviewed | Recovered in shared | Extra with RNA | Still held |
| --- | ---: | ---: | ---: | ---: |
| Only the full-read clean test failed | 351 | 139 | 0 | 212 |
| Strongest three-vote subgroup of those 351 | 109 | 94 | 0 | 15 |
| Nearby Germline change on the same fragments in that subgroup | 18 | 18 | 0 | 0 |
| Original RNA rescue was the sole reason for exclusion | 26 | 0 | 26 | 0 |
| Strong exact RNA evidence | 126 | 8 | 14 | 104 |
| Strong exact RNA and weak tumor DNA | 14 | 0 | 0 | 14 |
| Strong exact RNA and low tumor ALT fraction | 14 | 0 | 5 | 9 |

All 15 remaining strong DNA exclusions failed the local fragment check. The 109 required at least five HQ tumor ALT templates and five exact eight-base matches with no normal signal. The review found no return of any of the 746 shallow, single-overlapping-pair calls or the 41 strong-normal calls. Both selections also excluded all 1,012 previously flagged observations across the two classes.

Strong exact RNA here means at least ten HQ templates, five HQ ALT templates, five exact eight-base matches, ALT fraction ≥10% and no mixed ALT. This is a diagnostic subset. V3 checked exact RNA evidence for all 1,304 Somatic observations with at least two HQ RNA ALT templates. The assisted set retains 895 of them. Among 126 strong exact RNA observations lost by v2, 104 remain held. Of these, 12 had shallow normal depth and 85 had adequate depth but failed a prior normal rule. Seven had other issues.

Weak tumor DNA in this RNA review means fewer than three HQ ALT templates or fewer than 20 HQ templates. Ten of those 14 lacked normal depth and four failed a normal ALT test. Low fraction means positive HQ tumor ALT below 10%. Two observations belong to both groups of 14. All five low-fraction observations with acceptable normal evidence entered the assisted set. RNA support alone cannot establish tumor specificity.

Of the 4,502 Somatic observations held by both manifests, 1,388 first failed tumor depth, ALT count or fragment diversity. Another 1,340 first failed the Somatic normal check and 1,277 first failed tumor conflict checks. These are ordered first failures. Several rules can apply at the same site. In shared, 2,665 Somatic and 327,452 Germline observations have no RNA templates. The shared rule preserves examples without observed RNA coverage.

### Remaining gaps

- **Difficult positives.** Of 1,673 Somatic SNVs with fewer than four focal tumor ALT templates, v2 retained seven and v3 retains 17. The assisted set retains 449 of 1,701 Somatic observations with a positive HQ tumor ALT fraction below 10%. Both arms still favor stronger DNA evidence. Across donors, shared Somatic retention ranges from 22.7% to 78.5%. The five folds range from 37.13% to 61.73%. Keep donor-level results visible.
- **Germline coverage.** Shared retains 534,099 SNVs and 30,672 indels. The largest group of held Germline observations missed exact three-base flanks in at least one library. This accounts for 17,031 of 43,182 still held. Nearby changes can disrupt exact matching. Among those held, 33,129 have at least 20 normal templates, five HQ normal ALT and 20% normal focal ALT. Treat them as unresolved.
- **Normal ALT distribution.** On the common evaluation regions, zero of 309,014 shared Germline SNVs with at least 20 HQ normal templates reach 95% HQ normal ALT. The original v5 training set also has zero among 318,428 there. CASTLE has 74,594 of 193,062, SEQC2 WES 12,806 of 33,484, SEQC2 WGS 17,800 of 45,622 and HG008 18,810 of 41,074. The missing group limits what this subset can teach. These comparisons describe distributions across different sources. HG009 remains sealed.

## Benchmark evidence

### Did the original workflow outperform DeepSomatic on SEQC2?

Yes for record-level F1 in all four archived comparisons. The final stage includes realignment rescue. It improved recall in all four and added one FP on WES MedExome. Indel F1 on that mask fell from 0.780 to 0.750. A workflow-level gain does not validate each label.

| Assay and mask | DeepSomatic TP | FP | FN | Final TP | FP | FN |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| WES LL, UKB | 1,048 | 38 | 1,252 | 1,063 | 37 | 1,237 |
| WES LL, MedExome | 563 | 19 | 266 | 570 | 20 | 259 |
| WGS IL, UKB | 2,168 | 19 | 132 | 2,172 | 14 | 128 |
| WGS IL, MedExome | 702 | 6 | 127 | 704 | 4 | 125 |

### How many additions match the SEQC2 export?

A separate test replays the locked shared rule on the historical post-quarantine SEQC2 exports for chromosomes 1 through 22. It preserves the original span screen for comparison with v2. Production Seq2Neo also checks equivalent repeat placements. Counts below require an exact allele and class match to the corresponding benchmark. Unmatched calls remain unresolved. These counts measure agreement within an existing call set. They do not measure discovery recall or truth for a Seq2Neo donor.

| Assay | Class | Type | v2 matched of retained | v3 matched of retained | Added matched | Added unmatched |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| WES LL | Somatic | SNV | 460 of 462 | 593 of 597 | 133 | 2 |
| WES LL | Somatic | Indel | 14 of 14 | 15 of 15 | 1 | 0 |
| WGS IL | Somatic | SNV | 881 of 881 | 903 of 903 | 22 | 0 |
| WGS IL | Somatic | Indel | 27 of 27 | 30 of 30 | 3 | 0 |
| WES LL | Germline | SNV | 8,239 of 8,465 | 11,022 of 11,402 | 2,783 | 154 |
| WES LL | Germline | Indel | 359 of 385 | 490 of 539 | 131 | 23 |
| WGS IL | Germline | SNV | 12,544 of 12,997 | 13,180 of 13,787 | 636 | 154 |
| WGS IL | Germline | Indel | 701 of 767 | 733 of 853 | 32 | 54 |

**Check Germline indels separately.** Only 32 of 86 added WGS indels matched. No equivalent shifted truth within 200 bases explained the other 54. For 30 of those 54, WES had at least two HQ exact eight-base ALT templates in both tumor and normal. The reciprocal WGS check supported all 23 unmatched WES Germline indels. Both assays use the same specimen and can share errors. Neither unmatched WES Somatic SNV met the two-template tumor test in WGS.

WGS Germline SNVs deserve review too. Of 790 added SNVs, 636 matched the benchmark. The match rate was 80.5% among additions and 96.5% among the 12,997 v2 observations. In the other assay, 77 of the 154 unmatched additions had at least two exact eight-base ALT templates in both libraries.

The post-lock check changed no labels. Optional `review/tN.bed.gz` masks under the checks directory cover every new Germline indel since v2. Use the donor's `tag` in place of `tN`. For a sensitivity experiment, exclude overlaps from all supervision in both arms. This removes 4,333 shared positives and 4,334 assisted positives. The 31,417 donor bases cover no other original observation.

### Did v3 reduce false positives when training with CASTLE?

The Round 8H replay uses **DNA features only**. It holds the CASTLE base and 153,764 previously screened Seq2Neo Reference observations fixed. The four archived training donors overlap 71,308 Germline and 669 Somatic v3 SNVs, compared with 64,537 and 635 for v2. V3 retains two of the 335 original weak Somatic SNVs in that archive. It excludes all 183 shallow pairs. Changes in class counts, scaling and optimization can affect the result.

The evaluation uses the same SEQC2 WES specimen on chr1, chr7 and chr8. The scored matrix covers 244 of 276 truth SNVs. The indel evaluation has 15 truth observations. Each cell below gives the median of three seeds, 1212 through 1214. For each seed, rank Somatic scores through the CASTLE control's observed true-positive count and include all ties. Apply the same ranking to CASTLE itself. The argmax columns show the original class decisions separately.

| Model | Ranked SNV FP, CASTLE | CASTLE + original | CASTLE + v2 | CASTLE + shared v3 | Shared v3 alone | Argmax SNV TP, CASTLE + v3 | Argmax SNV FP, CASTLE + v3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| XGBoost+ at 160 rounds | 193 | 646 | 198 | 173 | 3,120 | 233 | 159 |
| Full Transformer at epoch 2 | 121 | 807 | 108 | 199 | 299 | 205 | 30 |
| Full Transformer at epoch 10 | 158 | 1,199 | 142 | 132 | 334 | 224 | 54 |

CASTLE with shared v3 produced fewer FP than CASTLE with the original labels in nine of nine paired rankings. It beat CASTLE with v2 in six and CASTLE alone in five. At the CASTLE FP budget it matched or exceeded CASTLE sensitivity in six. At the lower of the two observed TP counts, v3 with CASTLE produced fewer FP than CASTLE in seven comparisons.

**An important failure remains at higher recall.** At epoch 10, seed 1214 required 502 FP for 236 TP, compared with 296 FP for CASTLE and 373 for CASTLE with v2. False positives from shallow overlapping pairs rose from 6 to 176. That increase accounts for 170 of the 206 excess FP. Excluding the training examples with this pattern did not eliminate the error on the test specimen.

At the original argmax decision, median weak SNV TP for CASTLE with shared v3 were 49, 23 and 40 in table order. CASTLE alone gave 50, 41 and 44. Median indel TP were 9, 9 and 11 with v3, versus 10, 10 and 11 for CASTLE. Median indel FP were 6, 16 and 13 with v3, versus 7, 5 and 17. Gains on SNVs do not guarantee gains on indels.

Only one extra Germline and eight extra Somatic labels from the RNA-assisted set intersected these archived features. Adding them to CASTLE with shared v3 changed median matched XGBoost+ FP from 173 to 187. No RNA feature entered the replay. It cannot estimate how a model learns from RNA.

The 45 historical control results reproduced alongside 24 new results. The seeds, model checkpoints and overlapping masks reuse observations. They provide no independent replication. No checkpoint or calling cutoff was chosen here. The `model_fork` Round 19 DNA experiment reduced WGS SNV FP in all six comparisons after replacing normal-supported training positives. It also lost real calls. Round 20 at `9c7a9d10` excludes Seq2Neo and RNA. Neither result clears formal mixed training.

## Evidence and release checks

The owner-only directory `operations/seq2neo-mixed-hq-v3_checks` contains the following evidence.

| Path | Contents |
| --- | --- |
| `partition.json`, `ledgers/`, `decisions/` | Every original observation, its disposition in each arm, its repeat endpoint and the first failed check or recovery route |
| `evidence/`, `support/` | Pinned donor evidence, readback coverage, caller votes, held cases and RNA checks |
| `audit/` | Counts by donor, fold, class and variant type, earlier review groups and common-region comparisons |
| `score/`, `public/`, `discord/` | Archived workflow results, label agreement and cross-assay read checks |
| `transfer/` | Per-seed results, paired rankings, fixed FP budgets and repeated errors |
| `review/` | Optional indexed removal masks and per-donor counts |
| `validation/`, `jobs/`, `code/`, `REPRODUCE.md` | Build, test and resource receipts, code snapshots and instructions for verification |

A rebuild from pinned evidence matched all 294 training files and 120 core audit files byte for byte. The checks compare the VCF lines with v5 and verify tabix reads, folds, disjoint masks and the v2 subset. The analysis uses recorded BAM digests, library identity, file sizes and index checks. It did not recompute whole BAM digests. The WES proxy reported older index timestamps. The recorded index checksums matched.

The 133 focused tests passed. The full Python run had 906 passes, 49 skips and one failure in `test_frozen_archive_integrity`. Four source files at `877dffe7` differ from the archive's producer revision. All 39 frozen code files matched `a7f9ba5a`. The separate archive check verified 90 evidence files and 108 metric rows. The archive remains unchanged.

The v3 dataset index SHA-256 is `03d93c15a1526f05f8752858e628436c0f936591115dfd6def467e2e48d3d347`. The partition SHA-256 is `6a61a582149909b9469a26e85936ff1a56127b08b7dce550ef21397c204a0ef7`.

A formal decision still needs a donor-held-out comparison of CASTLE alone, CASTLE with the shared v3 labels using DNA, and the same labels with paired DNA and RNA. Keep discovery, negative supervision, donor folds and evaluation regions fixed. Check weak calls, normal support and indels at matched sensitivity. Use the optional masks to measure the contribution of newly recovered Germline indels.
