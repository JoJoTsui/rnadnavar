# Agent task: build dataset v3 candidate-matched reference negatives

You are a data-preparation agent working in the labelling repository:

```text
/t9k/mnt/hdd/work/Vax/pipeline/rnadnavar
```

Execution is authorized for **dataset preparation only**. Model training,
fine-tuning, prediction, benchmark evaluation, candidate generation, mapping,
variant calling, RNA realignment and VEP are **out of scope** and must not be
run.

## Read first

1. `docs/METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md`
2. `/t9k/mnt/hdd/work/Vax/candidate_vcf/docs/experiments/wes-reference-label-audit-2026-11-19/dataset-preparation-v3.md`
3. `/t9k/mnt/hdd/work/Vax/candidate_vcf/docs/experiments/wes-reference-label-audit-2026-11-19/README.md`

The spec is authoritative for eligibility, strata, caps, schema and handoff.
If the spec and this prompt disagree, follow the spec and report the conflict.

## Goal

Build a new immutable dataset supplement for the **58 train-pool samples**:

```text
output_dataset_v3_20261119/
  reference_negatives.tsv.gz
  excluded_ambiguous.tsv.gz
  hard_anchor_manifest.json
  summary.json
  provenance.json
  README.md
  handoff.json
```

The supplement contains candidate-matched **Reference** negatives from the
existing `native.vcf.gz` intermediates. It does **not** change Somatic or
Germline labels. The approved parquet remains the hard-anchor source; the
supplement is merged with it by the model repo later.

## Non-negotiable rules

- Do not modify any input VCF, parquet, BAM, BED, reference or approved release.
- Do not relabel Somatic/Germline/Reference in the approved release.
- Do not use `N_SUPPORT_CALLERS=0` as a reference criterion. It counts tumor
  ALT >= 3 support, not reference support.
- Do not use RNA as a Reference criterion.
- Do not add ALT >= 4 hard negatives.
- Do not use TFRecords or automatic `make_examples` labels.
- Do not train, fine-tune, predict or evaluate any model.
- Do not install packages or use the network.
- Use only the 58 train-pool samples; exclude the 5 reserved and 3
  cohort-excluded samples.
- Refuse to overwrite an existing non-empty output root.

## Eligibility (exact)

For each native `NoConsensus` record:

1. `FILTERS_ORIGINAL` contains `deepsomatic:RefCall`.
2. DeepSomatic `GT` is `0/0`.
3. DeepSomatic `PL` has three values and `PL[0]` is strictly smallest.
4. DeepSomatic `GQ >= 20`.
5. DeepSomatic `DP >= 10`.
6. Biallelic canonical ACGT ALT; no symbolic/multiallelic record.
7. Inside the WES capture BED; canonical contig.
8. No other-caller ALT support:
   - Mutect2/Strelka `AD_BY_CALLER` ALT >= 2 → exclude;
   - Mutect2/Strelka `FILTERS_ORIGINAL` `PASS` or `GERMLINE` → exclude;
   - missing/`.` is expected and is not a rejection.
9. Normal alt is 0 for every caller where `NORMAL_AD_BY_CALLER` is present.
   If all normal fields are missing, allow the row with `normal_missing=true`
   and count it; do not invent a normal genotype.
10. No duplicate `(sample_id, CHROM, POS, REF, ALT)`.

Strata and caps:

| Stratum | Reason | ALT | VAF | DP | Cap/sample |
|---|---|---|---:|---:|---:|
| `ALT2_5_12` | `conflicting_native_reference_alt` | 2 | 0.05–0.12 | 20–39 | 6k–12k |
| `ALT2_ge12` | `insufficient_native_class_depth` | 2 | >0.12 | 10–19 | 4k–8k |
| `ALT1_optional` | any eligible reason | 1 | any | any | 1k–2k |
| `ALT3_optional` | any eligible RefCall reason | 3 | <=0.12 | >=10 | 1k–2k |

Exclude `insufficient_native_class_confidence` (GQ < 30) for the first run.
Rank by `sha256(sample_id|CHROM|POS|REF|ALT|dataset_v3_20261119)` and take the
first `cap` rows per stratum/sample. Record the exact cap in `summary.json`.

## Parsing notes

`native.vcf.gz` is an 8-column, sampleless VCF. Useful INFO tags:

- `FILTERS_ORIGINAL` — per-caller native filter, `caller:filter` joined by `|`.
- `AD_BY_CALLER` — per-caller `ref,alt`.
- `DP_BY_CALLER`, `VAF_BY_CALLER`.
- `GT_BY_CALLER`, `NORMAL_*_BY_CALLER`.
- `CLASSIFICATION_RATIONALE` — contains `deepsomatic_filter:...`,
  `deepsomatic_tumor_AD:ref/alt`, `deepsomatic_tumor_DP:...`,
  `deepsomatic_tumor_GQ:...`, `deepsomatic_tumor_PL:a/b/c`,
  `deepsomatic_tumor_GT:a/b`, and `decision:<reason>`.
- `N_SUPPORT_CALLERS` — **not** a reference criterion.

Use `pysam` or `cyvcf2` if already available; otherwise parse the gzipped text
with the standard library. Do not install anything.

BED is 0-based half-open; VCF POS is 1-based. Use the reference span
`[POS-1, POS-1+len(REF))` and require BED overlap. Exclude non-canonical
contigs.

## Implementation

Create a new script, for example:

```text
scripts/build_dataset_v3_reference_negatives.py
```

and a focused test file under `tests/`. The script must support:

```bash
python -B scripts/build_dataset_v3_reference_negatives.py preflight \
  --out <new-root>

python -B scripts/build_dataset_v3_reference_negatives.py dry-run \
  --samples PRJNA298330_3942 --out <new-root> --preview-dir <new-temp>

python -B scripts/build_dataset_v3_reference_negatives.py pilot \
  --samples PRJNA298330_3942,PRJNA298330_3812,PRJNA298376_4007 \
  --out <new-root>

python -B scripts/build_dataset_v3_reference_negatives.py full \
  --out <new-root>
```

Requirements:

- deterministic output for the same inputs/seed;
- atomic publish; retain partial output on failure for diagnosis;
- source hashes verified at start and end;
- code/environment/command provenance recorded;
- `reference_negatives.tsv.gz` sorted by sample, chrom, pos, ref, alt;
- `excluded_ambiguous.tsv.gz` with a reason column;
- `summary.json` counts per sample/stratum, cap, selected/excluded, normal
  missing, other-caller missing;
- `handoff.json` as specified in the dataset spec.

## Execution order

1. `preflight` — verify 58 train samples, native VCF/index presence, BED,
   reference, output path empty, approved parquet hash.
2. `dry-run` on one sample — print/validate counts; do not publish.
3. `pilot` on three samples — publish a pilot root; validate schema, caps,
   duplicates, normal/other-caller rules.
4. Review the pilot summary.
5. `full` — 58 train-pool samples; publish atomically.

Stop and report if any precondition fails. Do not silently relax a rule.

## Acceptance

- Exactly 58 train-pool samples; no reserved/excluded samples.
- No duplicate allele keys.
- Every selected row satisfies the eligibility rules.
- Caps respected per sample/stratum.
- No ALT >= 4; no `insufficient_native_class_confidence`; no RNA-derived
  Reference decision.
- Source hashes unchanged.
- Row counts match `summary.json`.
- `handoff.json` points to the approved parquet and the new supplement.
- The labelling workflow's existing labels are untouched.

## Deliverables

- New script + test file in the labelling repo.
- Pilot output root with `summary.json`, `README.md`, `handoff.json`.
- A short execution report with:
  - commands run;
  - counts per stratum/sample;
  - cap chosen;
  - normal/other-caller missing counts;
  - any excluded/rejected patterns;
  - input/output hashes;
  - confirmation that no source or label file changed.
- Commit the new script/test/docs on a task branch. Do not push.
- Do not train or evaluate a model.

## Stop conditions

- Missing native VCF/index or approved parquet hash mismatch.
- Any selected row fails eligibility.
- Any duplicate key.
- Any reserved/excluded sample included.
- Output root non-empty.
- Any source file changed.
- Any ambiguity in the eligibility rules that the spec does not resolve.

Stop and report the exact condition; do not improvise.
