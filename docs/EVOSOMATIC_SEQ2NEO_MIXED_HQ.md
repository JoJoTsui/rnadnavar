# Seq2Neo mixed HQ v2 for DNA and RNA development

**Use the v2 subset for controlled comparisons with CASTLE. Keep Seq2Neo-only training, formal mixed training and calibration on hold.** The [v5 labels](EVOSOMATIC_FORMAL_INPUTS.md#seq2neo) admitted shallow Somatic calls supported by one overlapping pair. That pattern was common among excess false positives on a separate exome.

The [historical DNA replay](#did-false-positives-fall-in-the-historical-experiment) shows the tradeoff. With v2 alone, XGBoost+ dropped from 3,411 to 31 median false positives but recovered zero weak true SNVs. At the same true-positive count as CASTLE, v2 alone cost more false positives in all nine comparisons across two models. CASTLE plus v2 improved five comparisons, tied one and worsened three. These four-donor results measure DNA transfer on one exome. The performance of a 29-donor model using RNA remains unknown.

## What to use

The catalog is `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets`. The release covers only Seq2Neo. Leave the v5 catalog, CASTLE control, public benchmark rosters and report donors in place.

| File under the catalog | Use |
| --- | --- |
| `training/seq2neo-mixed-hq-v2/seq2neo/train.json` | Start here. Each of 29 donors has one indexed positive VCF shared by the DNA-only and DNA–RNA arms, plus two indexed exclusion BEDs. |
| `training/seq2neo-mixed-hq-v2/INDEX.json` | Check the assembly, roles, hashes, original report-only manifest and CASTLE comparison. |
| `operations/seq2neo-mixed-hq-v2_checks/` | Inspect `partition.json`, `ledgers/`, `delivery/`, `guard-expression/`, `pairing/`, `g-*-tables/` and `METHODS.md`. These contain private audit evidence. |
| `operations/seq2neo-label-audit-20261227/REPORT.md` | Reproduce the initial v5 examination. See also `RETROSPECTIVE.md` in the same directory. |

| GRCh38 train, chr2–20 | Original | Retained SNVs | Retained indels | Total retained | Held |
| --- | ---: | ---: | ---: | ---: | ---: |
| Germline | 607,973 | 471,803 | 26,339 | 498,142 (81.9%) | 109,831 |
| Somatic | 9,116 | 4,105 | 278 | 4,383 (48.1%) | 4,733 |

All 502,525 retained rows preserve their original keys, classes and VCF contents, including the source marker `TRAINING_ELIGIBLE=NO`. The manifest limits use to retrospective development. Count a donor and allele once per arm. Keep each donor's views in the same fold. The five original folds retain both classes, with 17–231 Somatic labels per donor and 695–1,035 per fold. The three largest Somatic contributions account for 15.8%. The seven report donors remain outside training, normalization, selection and calibration.

**Keep the two masks separate.** VCF POS is one-based. BED spans are zero-based, half-open and include the anchor and every equivalent placement in a repeat. Check the complete allele span at the training join.

| Donor field | Donor-specific bases | Rule |
| --- | ---: | --- |
| `withheld_bed` | 259,649 | The 114,564 held positives remain unknown. Exclude overlapping examples, including a different ALT at that site. |
| `reference_exclusion_bed` | 909,923 | Protect every original positive, retained or held. Exclude overlapping **future negatives only**. Applying this mask to positives would remove the entire selection. |

An omitted allele or covered site cannot establish a negative label. No new candidates or Reference labels were created. For future use with `candidate_vcf` at `82c5f31e`, keep `training.reference_policy = "explicit_truth_only"` and `training.training_random_emit_ref_sites = 0`. Require separately reviewed negative evidence. Check discovery separately from label admission. Ordinary paired calling applies a normal fraction ceiling of 0.5. Training discovery leaves this bound disabled by default. Verify the actual training and calling rosters before fitting.

Verify the release from the pipeline root with the project environment.

```sh
catalog=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets
.venv/bin/python -m scripts.verify_seq2neo_refinement "$catalog"
(cd "$catalog/operations/seq2neo-mixed-hq-v2_checks" && sha256sum --check --quiet SHA256SUMS)
```

The dataset index SHA-256 is `1f3a5bae43e96dad94eb49374d7f7333a0269a0374d1f37daa4784df8158854c`. The partition SHA-256 is `17f6ebe55ff2da0c18a36ca9e21cc61b5b9fd2b191e1fbb627283b9ae56c6ae6`.

## What the v5 audit established

The audit covered 624,313 positive donor-allele observations on GRCh38. The 29 training donors contributed 607,973 Germline and 9,116 Somatic labels on chromosomes 2 through 20. Seven report-only donors contributed 7,224 observations on chromosomes 21 and 22. A label is a reviewed, fallible observation. There is no independent biological truth for these tumors.

The main risk comes from how the labels entered the data. A native tumor Somatic PASS could bypass the minimum depth used for Germline and the historical reviewed Reference evidence. At fewer than 20 tumor and 30 normal eligible read ends, 746 of 8,741 training Somatic SNVs had both ALT ends on one overlapping pair. These occurred in 28 donors and all five folds. No Germline SNV or reviewed Reference SNV had this pattern. An internal report using the same rule can look good while missing the failure. RNA offered limited independent evidence. Of those 746 sites, 567 had no informative RNA template. Only four had two high-quality RNA ALT templates, all with previous RNA support.

On 57,599,229 shared callable bases, the same one-pair pattern occurred in 173 of 4,774 Seq2Neo Somatic SNVs, 0 of 3,645 provisional CASTLE SNVs, 5 of 801 SEQC2 WES SNVs, 0 of 801 SEQC2 WGS SNVs and 0 of 130 HG008-T draft SNVs. The exome difference persisted after matching both read depths. The two SEQC2 assays represent one specimen. HG008-N calls are descriptive. No qualified HG009 truth was identified in the catalog or the [NIST release directory](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG009/). HG009 stays sealed.

In Round 8H, adding four Seq2Neo donors increased SEQC2 exome false positives in all 21 paired runs. For XGBoost+ across chr1, chr7 and chr8, median FP increased from 200 to 848 and median TP increased from 234 to 236. At 234 TP, ranking the previously called SNVs still gave 193 versus 655 median FP. Of 824 distinct additional FP, 560 had the low-depth overlapping pair. This experiment also changed the training mix and normalization. These comparisons share one specimen.

A second risk involves inherited or misaligned alleles. Forty-one Somatic SNVs met the strong matched-normal screen. Fourteen also showed the same 17-base ALT sequence in the tumor and normal of a different donor with a Germline label. Conversely, 549,893 of 550,728 adequately covered Germline SNVs showed strong normal support. Combinations of nearby variants explained 172 of 265 strict Germline discrepancies. In a same-specimen SEQC2 exome replay, the earlier workflow recovered only 11,304 of 58,857 benchmark Germline SNVs. Missing alleles must remain unknown.

Round 18 on `model_fork` showed a separate donor effect. Replacing added H1437 examples while preserving class and edit type removed 37 of 38 recurring excess normal-support SNV FP in all six comparisons. Those experiments used DNA without Seq2Neo or RNA. Only five v5 training Somatic indels had two or three tumor ALT templates. Seq2Neo offers little evidence for that particular weakness.

The initial audit index SHA-256 is `39d2a21de175029c4b6e30a5568dc34560a6467c801ce6dd5360c13bbb13a723`. The Round 18 report is in `EvoSomatic_Pileup/docs/experiments/2026-12-27-round18-controlled-dna.md` at `b248e4a0f46c0332786997724474951f5e00ddd2`.

## How the subset was chosen

The primary policy was fixed on training evidence before the new benchmark comparisons. A subsequent check of repeat placements added one technical safeguard before the final replay. Each decision uses the donor's own DNA. No expression, RNA ALT, donor recurrence, report labels, public truth coordinates or model scores enter selection.

- Both classes need native tumor DP and summed AD of at least 20, ALT AD of at least 3, and 20 high-quality (HQ) DNA templates in each library. Require at least three HQ tumor ALT templates, two clean ALT templates, two distinct ALT fragment spans and both paired orientations. Exclude overlapping positive spans and original multiallelic splits. In either library, competing and mixed ALT templates together may contribute at most 10% of consensus templates. Also cap that count at half the focal ALT count in tumor and in Germline normal.
- Somatic needs a DNA decision before RNA rescue and at least two PASS votes among DeepSomatic, Mutect2 and Strelka. Require DeepSomatic PASS or RefCall. Of 4,383 retained, 3,596 have all three votes. The other 787 include 528 DeepSomatic RefCall records with both other votes. Exclude any HQ normal ALT or mixed normal ALT. Allow one lower-quality normal ALT only with 50 or more normal templates and a tumor HQ ALT fraction at least four times the normal consensus ALT fraction.
- Germline needs native GERMLINE, five HQ normal ALT templates, two clean normal ALT templates and at least 20% normal consensus ALT. These requirements select well-supported inheritance. Incomplete recovery of Germline remains an important limitation.

The Round 17 count groups mates. HQ means supporting base quality ≥20 and mapping quality ≥30. Clean support also excludes soft clipping, nearby mismatches, bases within five bases of read ends and residual edit distance after accounting for the focal edit. Distinct spans and read names are proxies for independent fragments. They cannot establish independent molecules.

### Why the extra mask matters

The primary DNA rule admitted 498,562 Germline and 4,385 Somatic observations. There were no shifted or duplicated keys in an independent normalization check. Even so, an indel within a repeat can have several equivalent placements. The Round 19 sequence check reproduced both allele paths for all 8,365 distinct primary indel keys. Of 280 primary Somatic indels, 231 allowed multiple placements.

For each donor, extend the full REF to the end of all equivalent shifts. Compare each resulting span with the merged capture intervals and with every other original positive, including already withheld and same-class records. The final rule excludes 322 more rows for incomplete capture and 100 for overlap. This removes 46 Germline SNVs, 374 Germline indels and two Somatic indels. Of 5,059,101 historical reviewed v5 Reference entries, 1,039 intersected the extensions. They must stay out of future negative supervision. The published version contains only the guarded set. The earlier decisions remain under `comparison/` in the checks directory.

### Which calls are lost or still uncertain

All 1,007 first-review sites and five additional flags were withheld. None of the 746 shallow single-pair cases, 41 strong-normal cases or 77 RNA rescues survived. These groups overlap. Of 693 original Somatic labels with a measured positive tumor HQ ALT fraction below 5%, only 79 survived. Below 10%, 411 of 1,701 survived. The rule removes many credible weak positives along with suspect calls.

The review queue `delivery/somatic-review.tsv.gz` covers 165 retained observations. Overlapping flags include 72 with one lower-quality normal ALT, seven with exactly three HQ tumor ALT templates, 79 below 5%, three that are Germline in another donor and 14 at extreme RNA depth. The three shared variants have 15, 71 and 217 HQ tumor ALT templates and zero HQ ALT in their own normals. Cross-donor recurrence is a review signal only.

### What the reads confirmed

The ordered audit reconciled all 617,089 observations. A sequential scan of the original tumor VCFs agreed with the indexed lookup at 617,069 exact matches and 20 absences. Thirty records with missing or incomplete depth evidence were withheld. For the 87 alignment libraries the check reused the parent BAM digests, compared current file sizes and rehashed the indexes and normalized RNA receipts. It did not rehash every BAM in full.

A fresh BAM readback covered both DNA libraries for all 9,116 Somatic labels and a reproducible sample of 1,856 Germline labels, balanced by donor, retention and edit type. All 20 tumor and 12 normal measurements reproduced. A separate sequence comparison required unambiguous template agreement and an end with mapping quality ≥30 and base qualities ≥20 across the entire ALT and both flanks.

With three bases on each side, every retained Somatic label had at least two tumor matches and no HQ normal match. Fifty had one lower-quality normal match. All 924 retained Germline observations sampled had at least two HQ matches in both libraries. With eight bases per side, 4,372 of 4,383 Somatic and 922 of 924 sampled Germline observations still met those criteria. Eight Somatic exceptions had multiple exact longer matches but only one passed quality. In each of the other three, 54, 189 or 105 templates shared one additional flanking difference. One such neighbor already appears in the withheld set. These checks use the same specimens and reads. They cannot validate the labels independently.

### Do the libraries match?

The first check used 228 spaced training Germline SNVs to compare each donor's tumor and RNA ALT fractions with the matched normal and each of the other 28 normals. Both normals needed at least 20 HQ templates on the same sites. A positive gap means the mean absolute difference from the matched normal was smaller. The units below are ALT fractions, with a full range of zero to one before differencing.

| Query and minimum HQ templates | Comparisons favoring own normal | Median shared markers | Median gap | Smallest gap |
| --- | ---: | ---: | ---: | ---: |
| Tumor DNA, 20 | 812 / 812 | 228 | 0.297 | 0.212 |
| Tumor RNA, 10 | 812 / 812 | 209 | 0.263 | 0.008 |
| Tumor RNA, 20 | 811 / 812 | 190 | 0.266 | −0.0025 |

The single reversal was a near-tie over 23 markers. At depth ten, the matched normal led on 28 markers. Both directions of the paired DNA comparison and the other donor's RNA favored their assigned normal. This small RNA panel warranted a separate check.

On a disjoint follow-up panel, the assigned normal was the closer match. We used 362 existing Germline markers from 25 other donors, selected using RNA depth without looking at the RNA allele. For the original near-tie, 309 markers were measurable. Mean absolute deviation was 0.148 from the assigned normal and 0.368 from the alternative. All 29 sites where the two normals differed by at least 0.8 in ALT fraction favored the assignment.

Each of the 19 chromosomes favored the assignment against all three alternatives tested. The smallest RNA gap after omitting one chromosome at a time was +0.146. These checks support keeping all 29 donor pairings. They cannot exclude low-level contamination. The two depth cutoffs in the follow-up retained the same sites. They provide one comparison per normal. See `pairing/` and `second-panel/` in the checks directory.

### RNA alignment tags

Use the normalized STAR alignments in the manifest. The v5 policy changes MAPQ 255 to 60 only for confirmed STAR records with integer `NH=1`. Preserve that convention across training and calling.

**Keep the current DNA clean-template rule out of the RNA pipeline.** The pinned counter requires an uppercase `NM` tag to compute residual edit distance. At the pairing markers, all 1,715,672 eligible RNA read ends carried `nM` and none carried `NM`. All 4,048,557 eligible DNA ends carried `NM`. This is consistent with the zero observations reaching two clean RNA ALT templates in the prior 617,089-row screen. The tag audit samples 228 markers. Missing tag support must be handled explicitly, without treating it as evidence against an allele. The reported RNA HQ count uses base and mapping quality and does not require the DNA edit-distance field.

## Checks against other labels

The common 57,599,229-base comparison applies just the comparable DNA read criteria to each source. It omits native caller and source-specific gates. The last column uses Germline SNVs with at least 20 HQ normal templates and measures the share with an HQ normal ALT fraction of at least 95%.

| Source | Somatic SNVs meeting read criteria | Germline SNVs meeting read criteria | Near-fixed ALT in normal |
| --- | ---: | ---: | ---: |
| Seq2Neo v5 | 2,603 / 4,774 | 286,499 / 322,315 | 0 / 318,428 |
| CASTLE provisional | 2,942 / 3,645 | 154,237 / 193,450 | 74,594 / 193,062 |
| SEQC2 WES | 360 / 801 | 18,743 / 45,802 | 12,806 / 33,484 |
| SEQC2 WGS | 692 / 801 | 35,248 / 45,802 | 17,800 / 45,622 |
| HG008-T draft and HG008-N descriptive | 119 / 130 | 38,111 / 41,074 | 18,810 / 41,074 |

The final rule retains 2,568 of the 4,774 Seq2Neo Somatic SNVs here. Assay depth, capture and caller ascertainment differ. Comparing labels at the same locus across unrelated tumors would give an invalid error rate.

A separate test replayed the original workflow on SEQC2 chr1–22 and applied the primary DNA criteria to its existing exports. This estimates loss from those criteria before the Seq2Neo-specific repeat and capture checks. The table counts exact allele matches on each source's benchmark masks. An unmatched allele can reflect representation, confidence limits or error.

| Export | Benchmark alleles | Matched / exported before | Matched / exported after |
| --- | ---: | ---: | ---: |
| WES Somatic SNV | 1,045 | 870 / 883 | 460 / 462 |
| WES Somatic indel | 39 | 31 / 31 | 14 / 14 |
| WES Germline SNV | 58,857 | 11,304 / 12,056 | 8,239 / 8,465 |
| WES Germline indel | 5,151 | 597 / 764 | 359 / 385 |
| WGS Somatic SNV | 1,053 | 996 / 998 | 881 / 881 |
| WGS Somatic indel | 39 | 33 / 33 | 27 / 27 |
| WGS Germline SNV | 59,533 | 13,212 / 14,323 | 12,544 / 12,997 |
| WGS Germline indel | 5,206 | 780 / 1,083 | 701 / 767 |

On WES the rule removed 11 unmatched Somatic SNVs at the cost of 410 exact matches. The earlier workflow also missed all 16,473 well-covered, near-fixed Germline SNVs on WES and all 23,318 on WGS. Of these, 11,459 and 22,420 respectively passed the new read criteria. Subsetting cannot recover missing labels. None of the 3,212 benchmark Germline SNVs among the 21,019 masked SNVs scored below had this near-fixed pattern. The missing group therefore cannot explain that historical FP surge directly.

## Did false positives fall in the historical experiment?

**Yes at the original decision rule. The Seq2Neo-only result depends heavily on lost sensitivity.** This replay uses archived DNA features from Round 8H. All Seq2Neo examples here are SNVs from four donors. No new sites were generated. This benchmark does not measure the quality of the 278 delivered Somatic indels, all 29 donors or the effect of RNA.

The CASTLE baseline uses the original 74,476 examples. Every arm with Seq2Neo includes the same 153,764 previously reviewed Reference examples. The masks exclude 64 of the archive's 153,828 Reference keys, including 30 at original spans. The original positives comprise 74,804 Germline and 1,428 Somatic SNVs. The v2 intersection has 64,537 Germline and 635 Somatic SNVs. The rows, normalization and optimizer paths can change with the subset. `OldSeq` and `NewSeq` use Seq2Neo alone. `OldMix` and `NewMix` combine sources, with DNA as the sole assay.

The SEQC2 exome evaluation keeps the original Aardvark masks for chr1, chr7 and chr8, the original argmax decision and seeds 1212, 1213 and 1214. Of 276 truth SNVs, 244 occur in the scored matrix. It also evaluates 15 truth indels. Counts below are component medians across the three seeds after summing chromosomes. A weak SNV has fewer than four focal tumor ALT templates. The same specimen is used throughout.

### XGBoost+ at 160 rounds

| DNA training | SNV TP | SNV FP | Weak TP | Shallow pair FP | Indel TP | Indel FP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CASTLE alone | 234 | 200 | 50 | 0 | 10 | 7 |
| Seq2Neo original | 222 | 3,411 | 41 | 794 | 11 | 338 |
| Seq2Neo v2 | 173 | 31 | 0 | 0 | 8 | 14 |
| CASTLE + original | 238 | 853 | 54 | 521 | 9 | 57 |
| CASTLE + v2 | 228 | 123 | 44 | 0 | 8 | 5 |

**The four-donor selection has a gap in weak training examples.** The original 1,428 Somatic SNVs included 335 weak sites. None of the 635 retained examples in this archive were weak. Across the complete 29-donor selection only 7 of 4,105 Somatic SNVs have fewer than four focal tumor ALT templates. CASTLE supplied 260 of 5,504 in the replay. Weak variants account for 60 of 244 scored SEQC2 truth SNVs. Lowering only the tumor ALT requirement would recover at most five Somatic SNVs under the other primary rules. This is a plausible contributor to the recall loss. Other changes in exposure and class balance also matter.

At the original argmax, 14 extra SNV FP relative to CASTLE recurred in **every** Seq2Neo-only v2 run. Eleven had at least four focal tumor templates and some normal ALT support. Six were exact SEQC2 Germline alleles. The groups can overlap. For CASTLE plus Seq2Neo the number of recurrent excess FP fell from 609 with original positives to three with v2. None of the 21,019 scored SNV keys matched a Somatic allele among the four donors' training examples. The errors can arise without repeating the exact training variant.

### What happens at equal sensitivity?

Rank the existing SNVs by the Somatic score minus the stronger alternative. First consider only called SNVs. At 173, 172 and 173 TP, Seq2Neo-only v2 had 28, 21 and 30 FP versus CASTLE's 8, 8 and 6. CASTLE plus v2 reached 226, 231 and 228 TP with 119, 118 and 129 FP versus CASTLE's 114, 157 and 146. All 9, 4 and 7 true calls lost from CASTLE in those combined runs had fewer than four ALT templates.

The following **exploratory** comparison continues down the full ranking, including scores below argmax, to reach the CASTLE count of 234 TP in each run. It includes tied groups intact. The last column instead limits FP to the paired CASTLE count of 206, 198 and 200. No operating threshold was selected.

| DNA training | FP at 234 TP, seed 1212 | Seed 1213 | Seed 1214 | TP at paired CASTLE FP budget |
| --- | ---: | ---: | ---: | --- |
| CASTLE alone | 194 | 193 | 186 | 234, 234, 234 |
| Seq2Neo original | 6,431 | 6,242 | 6,165 | 53, 59, 37 |
| Seq2Neo v2 | 5,882 | 5,092 | 7,926 | 202, 197, 202 |
| CASTLE + original | 833 | 554 | 646 | 221, 221, 223 |
| CASTLE + v2 | 194 | 198 | 217 | 234, 234, 231 |

Requiring the same sensitivity exposes substantial remaining risk in the Seq2Neo-only scores. Even the combined arm matched CASTLE once and cost 5 and 31 extra FP in the other runs. The large increase in the Seq2Neo-only arm includes terminal groups of 65, 35 and 3 tied scores. Each group reached exactly 234 TP.

On the separate HCC1954 validation panel, CASTLE, CASTLE plus v2 and v2 alone had 42, 42 and 33 TP and 53, 45 and 4 FP. On the HCC1954 proximity panel they had 1,386, 1,384 and 1,151 TP. Across seven Seq2Neo report donors with 83 labeled SNVs they had 68, 65 and 60 TP, 181, 0 and 0 reviewed FP, plus 715, 6 and 3 unreviewed calls. Original Seq2Neo alone produced 3,047 unreviewed calls there. Keep those calls unknown. These donors share the original label policy.

### Full Transformer at two fixed checkpoints

| Epoch | DNA training | SNV TP | SNV FP | Weak TP | Shallow pair FP | Indel TP | Indel FP |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | CASTLE alone | 221 | 124 | 41 | 4 | 10 | 5 |
| 2 | Seq2Neo original | 212 | 1,203 | 38 | 604 | 6 | 173 |
| 2 | Seq2Neo v2 | 166 | 43 | 8 | 9 | 2 | 9 |
| 2 | CASTLE + original | 234 | 1,751 | 50 | 723 | 11 | 45 |
| 2 | CASTLE + v2 | 207 | 31 | 25 | 0 | 10 | 11 |
| 10 | CASTLE alone | 228 | 177 | 44 | 4 | 11 | 17 |
| 10 | Seq2Neo original | 213 | 1,478 | 38 | 739 | 3 | 147 |
| 10 | Seq2Neo v2 | 196 | 87 | 21 | 25 | 6 | 52 |
| 10 | CASTLE + original | 234 | 1,822 | 50 | 737 | 11 | 67 |
| 10 | CASTLE + v2 | 220 | 79 | 36 | 3 | 9 | 14 |

Within called SNVs at the lower TP count of each pair, Seq2Neo v2 alone cost more FP than CASTLE in all six comparisons. CASTLE plus v2 cost fewer in all six. With scores below argmax included, the latter advantage held in five comparisons. The exception at epoch ten cost 77 extra FP to reach 236 TP. The table reports every seed in order.

| Epoch | CASTLE TP targets | CASTLE FP | Seq2Neo v2 FP | CASTLE + v2 FP |
| ---: | --- | --- | --- | --- |
| 2 | 229, 218, 221 | 114, 121, 164 | 450, 293, 651 | 108, 93, 137 |
| 10 | 220, 228, 236 | 158, 153, 296 | 355, 305, 662 | 76, 142, 373 |

Indel errors varied by seed. In the combined v2 arm at epoch two one run produced 37 indel FP, including 31 with fewer than four supporting templates. The other runs produced 3 and 11. Seq2Neo v2 alone produced 107, 26 and 52 indel FP at epoch ten. The raw SNV improvement cannot establish stable indel performance.

### Decision from the replay

**Keep Seq2Neo-only training on hold.** At the CASTLE TP count, Seq2Neo v2 alone cost more FP in all nine paired rankings. CASTLE plus v2 cost fewer in five, the same in one and more in three. The nine comparisons share training data and one test specimen. These counts describe sensitivity to model, checkpoint and seed. They are not independent replications. Keep the paired development option, preserve independently supported weak calls in the control sources and do not tune a threshold here.

The private checks contain `validation/paired-summary.json` for the 45 outcomes and 60 paired comparisons. The raw, within-call and full-ranking results use different decision rules. The full-ranking check is exploratory. See `GUARDED_REPLAY.md`, `RESIDUALS.md`, `support-gaps/` and `residuals-*/`.

## Limits on mixed training

Of the 4,383 retained Somatic labels, 2,530 have no RNA templates. Only 845 have two or more HQ RNA ALT templates, including 693 with earlier RNA support. Depending on the donor this fraction ranges from 3.1% to 41.8%. Of 498,142 retained Germline labels, 284,043 have no RNA templates and 138,882 have two or more HQ RNA ALT templates. Missing RNA must be represented explicitly. Do not treat lack of expression as evidence against a DNA allele.

The fraction of retained Somatic observations with two HQ RNA ALT templates ranges from 13.6% to 25.0% across the five folds. Only 54 of 411 variants below 10% tumor HQ ALT fraction have that much RNA support. Even with at least 20 HQ RNA templates, 198 of 853 Somatic observations have no consensus RNA ALT. Requiring RNA ALT would discard 3,538 Somatic labels and change the population being learned.

An exploratory comparison matched 3,510 of 4,105 retained Somatic SNVs to Germline SNVs by donor, tumor and normal DNA depth and tumor ALT fraction. It covered 28 donors. The rate of missing RNA was similar after weighting Germline to the Somatic distribution (59.3% Somatic and 60.6% Germline). With at least ten HQ RNA templates and additional matching on RNA depth, only 574 of 971 Somatic SNVs had comparable Germline data. Among these, 26.1% of Somatic and 17.0% of weighted Germline SNVs had no consensus RNA ALT. The within-fold difference for no RNA ALT ranges from −2.4 to +21.2 percentage points. These comparisons describe only the matched subset. See `guard-expression/matched.tsv` for coverage, strata and effective sample sizes.

**Keep curation data out of predictive features.** Among the DNA-matched SNVs, recorded source gnomAD frequency exceeded 0.1% for 97.8% of weighted Germline and zero Somatic observations. Frequency was missing for 41.5% of Somatic and 0.12% of weighted Germline. Even a missingness flag can reveal the source policy. The released VCF INFO fields are limited to `DS_LABEL`, `THREE_CLASS_POLICY` and `TRAINING_ELIGIBLE`. Use those only for supervision and provenance. Exclude the source annotations, caller votes, review flags and decision ledgers from features.

The private `delivery/rna-depth-review.tsv.gz` lists 741 Germline and 14 Somatic observations with at least 10,000 eligible RNA read ends. Fifty-two reach 100,000 and the peak is 1,565,550. These counts measure potential traversal cost. Actual candidate generation may apply different limits. Check depth handling before creating examples. No expression-based exclusions were applied.

The `model_fork` Round 19 design at `39aa14d78a0c1ffcd8b4f40f3be9275d03d91fdb` covers DNA and excludes Seq2Neo and RNA. It supplies no mixed-training clearance. A formal decision still needs a donor-held-out comparison of CASTLE alone, CASTLE with these DNA labels and the same training set with RNA. Keep discovery, exposure, masks and reviewed negative evidence comparable. Report FP by donor and support, recall at low ALT fractions, indel errors, unscored calls and changes at fixed TP on independent specimens. A recurrence of the FP excess or a material weak-call loss keeps training on hold.

## Earlier diagnostic comparisons

The initial policy and eight-arm protocol were fixed before the new benchmarks. That comparison retained 498,562 Germline and 4,385 Somatic observations across the cohort. The repeat check changed seven training Germline keys in the four-donor subset and removed 34 additional historical Reference rows. The earlier controls below help explain the selection. Use the v2 replay above for the final rows.

The original XGBoost+ and Full Transformer controls reproduced all archived scores. The early tree arms retained the same CASTLE base. Except where indicated they used all 153,828 old Reference keys. The screened arm removed the first 30 Reference conflicts. Component medians are over the same three seeds.

| XGBoost+ arm | SNV TP | SNV FP | Shallow pair FP | Indel TP | Indel FP |
| --- | ---: | ---: | ---: | ---: | ---: |
| CASTLE base | 234 | 200 | 0 | 10 | 7 |
| Original WES addition | 236 | 848 | 496 | 9 | 61 |
| HQ | 230 | 137 | 0 | 8 | 6 |
| Random positives matched by donor and class | 233 | 321 | 112 | 9 | 34 |
| HQ positives repeated to original counts | 231 | 142 | 0 | 8 | 6 |
| Filter only Somatic | 231 | 129 | 0 | 8 | 6 |
| Drop only 183 shallow pairs | 237 | 329 | 82 | 9 | 35 |
| HQ positives without added Reference | 235 | 214 | 0 | 9 | 8 |
| HQ excluding 30 legacy Reference conflicts | 230 | 127 | 0 | 8 | 4 |

Filtering Somatic alone captured much of the improvement. Random downsampling and removing only the obvious one-pair failures left more FP. This supports addressing multiple admission problems. Positive-only additions still exceeded the CASTLE median FP. Keep the VCFs separate from the later decision about supervision for Reference.

Seq2Neo-only fits with those first 30 conflicts removed also showed the tradeoff. At the original decision rule XGBoost+ fell from 222 TP and 3,443 FP to 173 and 31. Full at epoch two fell from 213 and 1,358 to 168 and 47. At epoch ten it fell from 217 and 1,769 to 194 and 58. At matched TP within calls the filtered runs still had more FP than CASTLE in all three tree comparisons and five of six neural comparisons.

With CASTLE, the primary rule reduced Full SNV FP in all six comparisons with the original addition. At epoch two one run lost 49 TP relative to CASTLE and produced 89 indel FP versus three in CASTLE. Of those 89 FP, 82 had fewer than four focal tumor templates. Only two recurred across all three primary fits. The private `rank/`, `tree-tables/`, `full-tables/`, `only-*-tables/` and `indels/` directories preserve the individual results, additional arms and full checkpoints.
