# EvoSomatic Seq2Neo label refinement and tensor-free v5 dataset, 21 December 2026

For current paired development, use the [Seq2Neo v3 selection](EVOSOMATIC_FORMAL_INPUTS.md#seq2neo).
This historical audit covers the package at
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets/model-inputs-v3`
(entry `README.md` / `INDEX.json`). Frozen v1/v2/v4.1 assets are unchanged.

## Herdr sessions and worktrees inspected

Read-only inspection of `EvoSomatic_Pileup` workspace `wF`:

- `model_fork` (`wF:t8`, pane `wF:p8`), main worktree
  `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Pileup`, branch
  `integration/continuous-bottleneck-validation`, HEAD `5c866a9a`
  (`record callable RNA sampler control`), working; tracked clean apart from
  pre-existing untracked `.tmp/`. Key docs:
  `docs/model/2026-12-19-argmax-followup.md`,
  `docs/model/2026-12-20-current-conclusion.md`, `experiments/castle/paired_support*.py`.
- `feat_fork` (`wF:tD`, pane `wF:pH`), worktree
  `/t9k/mnt/joey/SHELL/.herdr/worktrees/EvoSomatic_Pileup-candidate-site-features`,
  branch `redesign/candidate-site-features`, HEAD `13f95808`
  (`Qualify staging benchmark evidence`), working; tracked clean with `.tmp/`
  scratch. Source of supplement replay, caller-column, G7/INDEL, normal-depth,
  RNA and feature-decision docs.
- `feat` (`wF:tF`, pane `wF:pM`), worktree
  `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Pileup.redesign-fragment-rna-precision`,
  branch `redesign/fragment-rna-precision`, HEAD `6570f943`
  (`Document replay graph speed boundary`), idle/clean. Source of matched RNA,
  label-origin and fragment integration evidence.

## Aggregated Seq2Neo labelling issues (INDEL and RNA emphasis)

1. **Weak supplementary labels**: train 578,310 rows (Reference 178,495,
   Germline 399,815, Somatic 0; 121,217 non-SNV = 51,075 Reference + 70,142
   Germline) and valid 7,370 rows (1,592 / 5,778 / 0; 1,169 non-SNV = 324
   Reference + 845 Germline). These are weak caller-derived labels with no
   independent adjudication and `training_approved=false`.
2. **Caller-column selection defect**: the historical supplement selector reads
   FORMAT column zero, while all 29 train and 7 validation donor Mutect2 and
   Strelka VCFs place normal first (`NORMAL`/`TUMOR` or `...DN`/`...DT`);
   DeepSomatic has one tumor sample. The 22-donor archived replay matched
   historical maps and showed visible pool changes; combined named-caller plus
   corrected-G7 correction removes 51,261/127,420 supplemental Reference SNVs
   (40.23%) from the training roster. The full 29-donor replay is now complete
   and independently reconciled: 29/29 training donors have normal-first
   Mutect2/Strelka, historical 22 + restored 7 maps both matched, and corrected
   named-tumor+G7 membership retains 76,159 / removes 51,261 / adds 16,333
   Reference SNVs (net -34,928 of 127,420, -27.41%) across 341,915 verified
   transitions (`checks/full_29_donor_caller_g7_replay_audit.json`).
3. **G7/F2 block-start and non-SNV comparator defects**: independent replay of
   all 63 samples confirms `supplement_training -> supplement_final` drops
   535,277 Reference rows = 355,425 SNVs + 179,852 `len(REF)>len(ALT)` rows,
   with zero insertions/MNVs/other. Train chr2-20 subset: 221,558 drops =
   152,568 SNVs + 68,990 deletions. Archived `evs-g7shape` report confirms
   deletion/interior rows 69,041 before / 68,909 removed / 132 kept while
   deletion/first 17,668 all kept and insertions 33,275 all kept; 17,668 of
   17,800 retained Reference deletions (99.26%) were first-in-block. Corrected
   block-start recount finds 69,326/127,420 (54.41%) supplemental Reference
   SNVs at first positions; corrected F2 would exclude 51,065 (40.08%). In the
   frozen recurrent subset at most 1 of 9 negative-to-Somatic calls intersects,
   so it does not explain model error or justify relabeling.
4. **INDEL label ambiguity**: v4.1 train non-SNV total 164,326 = primary 43,109
   (42,733 Germline, 376 Somatic, 0 Reference) + supplement 121,217. Valid
   non-SNV 1,592 = primary 423 (421 Germline, 2 Somatic) + supplement 1,169.
   Long/edge indel audits show excluded deletion controls mostly zero tumor ALT
   (166/232) with 25/232 >=2, retained first-position deletions often shared in
   normal (35/56 >=2 with normal >=2), competing-allele templates in 16-49 bp
   sites (514/530 zero-ALT tumor deletions had other-allele templates), 20,697/
   20,761 (99.69%) equal-length interior conflicts having no interior gap, and
   no isolated requested event. Allowing ungapped reciprocal disagreements
   improves control coverage 8/16 -> 14/16 deletions and 0/4 -> 2/4 insertions
   without changing votes/labels. No blind restoration or relabeling is
   authorized.
5. **RNA-covered concentration and sampler/presence defects**: on the 45,895
   validation selection rows DNA-only and RNA-plus recovered the same 38/43
   positives, but RNA-plus had 12 more FP and 9 of 12 net extra FP came from
   supplemental Germline; primary-only F1 reverses the RNA gain (DNA 0.9114 vs
   RNA 0.8861 at C2). Same-checkpoint masking exchanges only false calls and
   keeps the supplemental total at 32; 8/11 RNA-exclusive supplemental
   Germline errors persisted under masking and 7/8 had zero retained RNA reads.
   The historical RNA-row selector used `features[:, -1] > 0`; in the RNA-delta
   wrapper the last column is `r_log_alt_ratio`, so only 13,503 of 383,118
   RNA-bearing primary rows entered the extra sample. Explicit collected,
   class-balanced and callable sampler retries all regressed SEQC2 (fixed
   contrast DNA/RNA F1 0.8009/0.8466; collected 0.7549/0.6124 at selected
   factor 0.125; balanced 0.7586/0.5575; callable 0.7576/0.7487). Removing the
   `rna_present` cohort-shortcut feature improved paired RNA transfer, while a
   fraction-only control gained only +0.0009 F1. Primary-only v4.1 feature
   strata show RNA>=1 in 2,235,385/5,676,883 train rows (Somatic 3,597/9,117)
   and 36,570/84,420 valid (Somatic 31/85); hard+RNA>=1 covers only 1,188
   Somatic train and 4 Somatic valid rows.
6. **Split and backend constraints**: the fixed validation split has 7 donors
   on chr21-22 and only two somatic indels; historical test (2 donors chr1) is
   label-withheld and 13 confirmation groups stay sealed; calibration is HOLD.
   Candidate coverage on SEQC2 WES_LL is 1,013/1,149 SNVs (88.16%) and 35/41
   indels (85.37%), so full-truth and candidate-conditional metrics must be
   reported separately. CASTLE Phase-1 v2 structured tensors and frozen
   Seq2Neo 39-column count matrices cannot be concatenated; mixed training
   requires a common Phase-1 v2 extraction for formal CASTLE and v5 Seq2Neo.

## Independent verification performed

- Joined frozen v4.1 source VCF provenance flags to all `dataset_v4_1` feature
  rows: train 6,255,193 and valid 91,790 rows, 0 mismatches; primary-only train
  has 5,676,883 rows (Reference 5,059,564; Germline 608,202; Somatic 9,117;
  SNV 5,633,774; non-SNV 43,109), valid has 84,420 (Reference 77,195;
  Germline 7,140; Somatic 85; SNV 83,997; non-SNV 423). Withheld supplement
  counts match the issue values above.
- Read all 36 donor DNA caller VCF headers: 29/29 train and 7/7 valid place
  normal first in Mutect2 and Strelka; DeepSomatic has one tumor sample;
  0 anomalies.
- Replayed all 63 sample `supplement_training -> supplement_final` pairs:
  exact subset/label checks, 535,277 Reference drops = 355,425 SNVs + 179,852
  REF-longer-than-ALT, 0 insertions/MNVs/other; train chr2-20 221,558 drops =
  152,568 + 68,990.
- Recomputed VAF/depth/hard/RNA feature strata for primary and supplement rows
  (recorded in `model-inputs-v3/statistics.json`) and verified external receipt
  hashes for G7, INDEL, RNA, route and model results.

These confirm the defects/selection issues above; they do not prove that all
supplementary rows are wrong, do not establish error causality from the G7
flag, and do not authorize relabeling or thresholded rules. The 29-donor full
caller replay and any corrected-label arm remain separate follow-ups.

## Updated dataset preparation (Seq2Neo v5)

Prepared in `model-inputs-v3`:

- `development/seq2neo_v5_primary_vcf/{train,valid}/` contains 36 bgzip VCFs +
  36 tabix indexes copied as exact primary-reviewed source subsets from frozen
  v4.1 VCFs (headers and record lines unchanged). The 29 train + 7 valid donor
  manifests (`development/seq2neo_v5_train.json`, `seq2neo_v5_valid.json`)
  record BAM/VCF paths, source and new VCF SHA-256 values, counts, excluded
  supplement counts and deterministic 5-fold selection (`roster index mod 5`).
- Train primary rows are 5,676,883 (5,059,564 Reference, 608,202 Germline,
  9,117 Somatic; 43,109 non-SNV); valid primary rows are 84,420 (77,195
  Reference, 7,140 Germline, 85 Somatic; 423 non-SNV).
- All supplement rows (578,310 train and 7,370 valid) are withheld from v5
  supervision. Supplement Somatic is zero. The retained primary class,
  variant and withheld counts close exactly to frozen v4.1 totals.
- `development/seq2neo_v5_label_policy.json` defines primary-only supervision,
  withheld supplement, primary indel scope, splits and diagnostic-only
  corrected-G7/removal arms.
- `benchmark/evaluation_protocol.json` and
  `development/seq2neo_v5_stratification_protocol.json` retain evaluation-only
  metadata and stratum definitions without storing feature tensors.
- The optional bounded CASTLE VCF sample
  (`development/castle_formal_sample_v1/`, seed 20261220, 100,400 rows across
  4 lines) retains 4 VCFs + indexes, manifest, summary and sampling plan only.
- Full 29-donor caller-column/corrected-G7 replay is recorded in
  `checks/full_29_donor_caller_g7_replay_audit.json` and is sensitivity
  evidence only; labels are unchanged.

### Tensor-free dataset versioning (2026-12-21)

Feature tensors, feature caches, tensor-derived strata, matched-weight arrays,
feature/extraction protocols and tensor receipts were removed from v5.
`development/dataset_version_policy.json` fixes the rule for v5 and all future
dataset versions: dataset versions contain labels, candidate VCFs/indexes, BAM
path references, donor/split manifests and provenance metadata only. Feature
designs and tensor layouts are separate artifacts and may change without
changing a dataset version. All future dataset roots must pass
`ops/verify_dataset_artifacts.py`.

Verification: `PYTHONDONTWRITEBYTECODE=1 python3 ops/verify_v3.py` passes on the
tensor-free package (VCF subset parity, counts/hashes, BAM/BAI paths, label
audit/F2/replay receipts, benchmark metadata and zero forbidden tensor/cache
artifacts). Frozen v1/v2/v4.1 baselines remain unchanged.
