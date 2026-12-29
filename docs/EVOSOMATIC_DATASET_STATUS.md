# EvoSomatic dataset status, 21 December 2026

For the current VCFs and donor roles, see the [input guide](EVOSOMATIC_FORMAL_INPUTS.md).
This snapshot covers the earlier packages at
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets/model-inputs-v2`
(entry `INDEX.json`, CASTLE/benchmark design and frozen Seq2Neo baseline
pointers) and
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets/model-inputs-v3`
(entry `INDEX.json`, Seq2Neo label audit and primary-only v5 preparation).
The [CASTLE settings](EVOSOMATIC_CASTLE_DATASET_SETTINGS.md) describe the earlier DNA-only design.

## Seq2Neo source inputs restored

The 21 December audit located all ten previously missing donor sets under
`/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/Rnadnavar/output/`. Seven were
training donors and three were validation donors in the v1 manifests.

- 36/36 development donors have all three source BAMs and indexes. The
  refreshed `model-inputs-v2` probe audit reports 36/36 complete, 0 missing
  BAMs and 0 missing BAIs; `checks/probe_v2.log` status is `passed`.
- All 30 restored BAMs passed `samtools quickcheck` and have non-empty `.bai`
  indexes.
- The 10 restored donor directories contain 260/260 expected entries: 30 BAMs,
  30 BAIs, 100 VCFs and 100 TBIs. All 60 restored caller DNA/RNA VCFs and
  their 60 TBIs are present and readable. This includes the seven training
  donors whose original caller VCFs were missing from the earlier feat_fork
  audit; the full 29-donor caller-column and corrected-G7 replay has now been
  completed and independently reconciled (`model-inputs-v3/checks/full_29_donor_caller_g7_replay_audit.json`):
  29/29 training donors normal-first, historical 22 + restored 7 caller maps
  matched, corrected G7 counts [127,420, 76,355, 148,500, 92,492], retained
  76,159 / removed 51,261 / added 16,333 (net -34,928 / -27.41%), 341,915
  transitions and 11 external receipt hashes verified.
- Across all 63 directories under `model-inputs-v1/seq2neo`, 1,584 symlinked
  entries resolve with 0 missing files (189 BAMs, 189 BAIs, 603 VCFs and 603
  TBIs). The machine-readable direct audit is
  `model-inputs-v2/development/seq2neo_source_input_audit_v1.json`.
- Caller DNA header check over all 29 train and 7 validation donors: all
  Mutect2 and Strelka VCFs place the normal sample in column zero
  (e.g. `NORMAL`/`TUMOR` or `...DN`/`...DT`), while DeepSomatic VCFs carry the
  single tumor sample. This preserves the documented caller-column concern for
  any corrected-label regeneration.

Frozen Seq2Neo v4.1 split remains unchanged: 29 train donors, 6,255,193 raw
rows (6,255,154 eligible after 39 unsupported Germline indels) and 7 validation
donors, 91,790 rows. Do not replace the frozen baseline with a new extraction
until a separately versioned corrected-label release is built and compared.

## CASTLE dataset status

- The 1,000,000-row exact-v2 CASTLE dataset is **DEMO ONLY**
  (`dataset_role: demo_only`, `formal_training_allowed: false`). It is a
  fixed Reference~=Germline roster with `ALT="."` reference rows.
- The formal training candidate roster is separate:
  `development/castle_dna_candidates_formal_v1/` with 72,342,062 concrete-ALT
  candidates (68,209,720 Reference, 3,912,375 Germline, 219,967 Somatic;
  Reference/Germline 17.43x, Reference/Somatic 310.09x, 94.29% Reference), zero
  dot rows, fully validated. Formal Phase-1 feature extraction and matched
  weights remain pending.
- DeepSomatic rules and Seq2Neo statistics are recorded in
  `development/castle_dna_formal_training_rules_v1.json` and
  `checks/castle_dna_formal_training_rules.json`. Detailed settings are in the
  CASTLE settings document linked above.

## Supplementary dataset quality issues

The supplementary dataset is `EvoSomatic_unified_candidates_20261207/dataset_v4`
(`supplement_final`), with v4.1 feature projections in `dataset_v4_1`. Direct
inspection of all 63 sample VCFs (1,459,580 rows; Reference 477,995, Germline
981,585, Somatic 0) found 0 malformed, duplicate, unsorted or count-mismatched
records against `fragment_gate_summary.json`. The 29 training donors on chr2-20
confirm the following.

- Frozen v4.1 training contains 578,310 supplement rows of 6,255,193 total
  (Reference 178,495, Germline 399,815, Somatic 0), before width exclusions
  588,136 raw chr2-20 supplement rows. Of the v4.1 supplement rows, 121,217 are
  non-SNV (51,075 Reference, 70,142 Germline). All supplement labels are weak
  caller-derived labels and are not independent truth.
- The historical G7/F2 fragment gate is broken for non-SNV alleles. Across all
  63 samples `supplement_training -> supplement_final` dropped 535,277
  Reference rows: 355,425 SNVs and 179,852 `len(REF)>len(ALT)` rows, with zero
  insertions or MNVs dropped. In the 29 training donors chr2-20 the drop is
  221,558 Reference rows: 152,568 SNVs and 68,990 `len(REF)>len(ALT)` rows
  (worktree audit resolves 68,909 as simple canonical interior deletions plus 81
  other non-SNV changes). Fragment QC shows why: dropped deletion Reference
  rows have `alt_fragments>=2` with `ref_fragments=0`, while all 33,505 retained
  Reference insertions and 9,443 retained MNVs have `alt_fragments=0`; the
  single-base comparator does not score non-SNV alleles properly.
- The corrected block-start recount finds 54.41% (69,326/127,420) of
  supplemental Reference SNVs are first positions in historical pileup
  windows; the corrected F2 rule would exclude 51,065/127,420 (40.08%). This
  flags a large exposure, but in the frozen recurrent subset it intersects at
  most one of the nine negative-to-Somatic calls, so it does not explain model
  errors or justify relabeling.
- The caller-column concern remains documented and reproduced in the feat_fork
  worktree: historical selector reads FORMAT column zero, while Mutect2 and
  Strelka place normal first in all 29 train and 7 validation donor headers.
  The historical 22-donor replay and the restored 7-donor replay both matched
  the historical maps, giving a complete externally reconciled 29-donor
  diagnostic replay (see `checks/full_29_donor_caller_g7_replay_audit.json`).
- Deeper indel audits (G7 long/sequence/mate/junction replay) show residual
  template conflicts and edge-only versus gap-related discordance; allowing
  ungapped disagreements improves control coverage from 8/16 to 14/16
  deletions and 0/4 to 2/4 insertions without changing votes or labels. These
  remain review and feature-design evidence, not a label correction or proven
  accuracy gain.
- Split integrity checks: the 29 train and 7 validation donor sets contain 0
  duplicate source groups after `group_fill_map.tsv` collapse; v4.1 receipt
  totals match dataset.json (train 6,255,193 rows with 5,238,059 Reference,
  1,008,017 Germline, 9,117 Somatic; valid 91,790 rows with 78,787 Reference,
  12,918 Germline, 85 Somatic).

No supplement labels, features, or historical decisions were changed. Keep the
frozen v4.1 baseline for reproduction; any corrected-label experiment requires
a separate release and paired comparison.

## Seq2Neo label refinement and tensor-free model-inputs v3

The Seq2Neo label audit and v5 dataset are recorded in
[EVOSOMATIC_SEQ2NEO_LABEL_REFINEMENT.md](EVOSOMATIC_SEQ2NEO_LABEL_REFINEMENT.md)
and `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets/model-inputs-v3`.

- Independent source-VCF/INFO verification confirms 0 join mismatches for
  6,255,193 train and 91,790 valid v4.1 labels and 36/36 caller headers
  normal-first. The historical F2 replay matches 535,277 Reference drops
  (355,425 SNVs + 179,852 deletion rows).
- V5 prepares 36 primary-only VCFs and indexes with 29 train + 7 valid donor
  manifests. Train has 5,676,883 primary rows (5,059,564 Reference, 608,202
  Germline, 9,117 Somatic; 43,109 non-SNV); valid has 84,420 (77,195 Reference,
  7,140 Germline, 85 Somatic; 423 non-SNV). The withheld supplement is 578,310
  train and 7,370 valid rows; supplement Somatic is zero.
- The full 29-donor caller-column and corrected-G7 replay is complete and
  externally reconciled in `model-inputs-v3/checks/full_29_donor_caller_g7_replay_audit.json`
  (29/29 normal-first; historical 22 + restored 7 maps matched; corrected G7
  counts [127,420, 76,355, 148,500, 92,492], retained 76,159 / removed 51,261
  / added 16,333 Reference SNVs, 341,915 transitions; sensitivity only).
- **Tensor-free dataset policy (2026-12-21):** v5 feature tensors, caches,
  tensor-derived strata, matched-weight arrays, feature/extraction protocols
  and tensor receipts were removed. `model-inputs-v3` contains only labels,
  VCFs/indexes, BAM path references, donor/split manifests, label audits and
  metadata. `development/dataset_version_policy.json` requires the same for all
  future dataset versions; `ops/verify_dataset_artifacts.py` enforces it.
  Dataset labels, VCFs and BAM references are immutable within a dataset
  version; feature designs and tensor layouts can change separately.
- `ops/verify_v3.py` passes on the tensor-free package; no feature extraction,
  model training or evaluation jobs are active in this dataset scope. Frozen
  v1/v2/v4.1 baselines remain unchanged.

## Feature/agent worktree snapshot

On 19 December the `EvoSomatic_Pileup` workspace `wF`, tab `feat_fork`
(`wF:tD`, pane `wF:pH`), was testing normal-template reliability and
depth-only feature reuse after
commit `9428ab23` (`Record indel control coverage, revised formal roster and
matched model priorities`). Recent commits include `74d05baf`, `cddf16ca`,
`004f9a38`, `dee3776a`, `ef1728a1`, `11708370`, `7957df28` and earlier
supplement audits. Its uncommitted work changes
`evosomatic/evolved_acp_model_v1.py`, `evosomatic/evolved_contrast_v1.py` and
`tests/test_evolved_contrast_v1.py` for the `templates_snv_depth` short-depth
test; do not overwrite that worktree.

## Backup

A self-contained physical backup with no symlinks was completed beside the
current dataset at
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets_complete_backup_20261219`
by rsyncing the logical `EvoSomatic_Datasets` tree with every existing symlink
referent materialized as a real file/directory.

Verified 2026-12-20T01:11:55Z against the source logical tree:

- 1,646,334 regular files, 89,009 directories, 32,389,187,704,728 bytes
  (29.458 TiB), 0 symlinks and 0 special entries in the backup.
- Source-to-backup path, size and mtime comparison: 0 missing, 0 changed and 0
  extra files. This covers VCFs, BAMs, regions, labels, features, references,
  manifests, checks, benchmarks and provenance under the dataset tree.
- Critical checksum manifests verified inside the backup:
  `model-inputs-v2/checks/versioned.sha256` (108 entries) and
  `model-inputs-v1/SHA256SUMS` (90 entries) both passed `sha256sum --strict -c`;
  37 key metadata/provenance files also match the source SHA-256.
- Source broken symlinks that cannot be materialized are recorded in
  `EvoSomatic_Datasets_complete_backup_20261219.source_broken_symlinks.txt`
  (941 total in historical workflow scratch trees, including 889 in two
  donor directories under `workflow/seq2neo/63`, 26 under
  `workflow/rnadnavar-results/examples/seq2neo`, 26 under
  `workflow/seq2neo/shared/runs`). Five source FIFOs are listed in
  `EvoSomatic_Datasets_complete_backup_20261219.source_special_files.txt` and
  were not copied into the backup.
- Machine-readable receipt:
  `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets_complete_backup_20261219.verification.json`.
  Parallel rsync runner logs are preserved beside it as
  `.runner_stage1`, `.runner_stage3`, `.runner_stage4`, `.runner_stage5`,
  `.runner_stage6` and `.runner_catchup`; the catch-up also captured 15 scratch
  files created in `artifacts/merged_wes_20261126/results/` during the copy.
- The `model-inputs-v3` package was added on 2026-12-20 after this verified
  backup snapshot and is not included in the 2026-12-19 backup totals.
