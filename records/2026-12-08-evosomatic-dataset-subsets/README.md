# EvoSomatic dataset sample subsets (2026-12-08)

Sample lists used for the EvoSomatic supplementary-dataset QC. The sets nest:
12 (subset) 44 (subset) 51 (subset) 63.

| File | Samples | Meaning |
|---|---:|---|
| `6_sample_ids.txt` | 6 | PRJNA298330_3942/_3948/_3978 + PRJNA298376_4060/_4115/_4207 |
| `12_sample_ids.txt` | 12 | the `merged_12s` training set (subset of the 44) |
| `44_sample_ids.txt` | 44 | the 44-sample merged cohort used before |
| `51_sample_ids.txt` | 51 | 44 + one representative of each of the 7 duplicate source groups |
| `63_sample_ids.txt` | 63 | the full cohort63 release |

Counts in `dataset_v4/unified_training_final` (main + credible supplement):

| Subset | Samples | Main | Supplement | Unified |
|---|---:|---:|---:|---:|
| 6 | 6 | 901,864 | 146,828 | 1,048,692 |
| 12 | 12 | 5,014,299 | 302,169 | 5,316,468 |
| 44 | 44 | 11,212,179 | 1,072,987 | 12,285,166 |
| 51 | 51 | 12,904,092 | 1,253,271 | 14,157,363 |
| 63 | 63 | 14,342,597 | 1,459,580 | 15,802,177 |

## Duplicate source groups (7 pairs, same individual)

- PRJNA298330_3812 = PRJNA298376_3812
- PRJNA298330_3942 = PRJNA298376_3942
- PRJNA298330_3948 = PRJNA298376_3948
- PRJNA298330_3978 = PRJNA298376_3978
- PRJNA298330_3995 = PRJNA298376_3995
- PRJNA298330_4007 = PRJNA298376_4007
- PRJNA298330_4096 = PRJNA298376_4069

Evidence: germline-variant containment 0.75-0.89 within each pair versus <= 0.24 for every other pair of the 58-sample pool. The 3812 suffix is not sufficient by itself: PRJNA298310_3812 is a different individual (containment 0.16-0.18).

## Sources

- Dataset root: `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_unified_candidates_20261207/`
- Release description and QC: `dataset_v4/README.md`, `SUPPLEMENT_QC.md`
- Generation record: `DATASET_GENERATION_RECORD.md`, `replicate_dataset.sh`
- Subset counts: `dataset_v4/unified_training_final/unified_manifest.json`
