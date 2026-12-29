# Full EvoSomatic training VCFs

`model-inputs-v5` contains **112 indexed GRCh38 VCFs** for future
DNA-only and mixed DNA–RNA training. Each row has one concrete ALT and
`INFO/DS_LABEL=germline` or `INFO/DS_LABEL=somatic`. Reference rows,
CVC candidate sites, training examples and model tensors are absent.
The [v4 package](EVOSOMATIC_MODEL_INPUTS_V4.md) documents the R16 pilot.

For paired development with CASTLE, use the [shared Seq2Neo v3
selection](#seq2neo) from this inventory. [Verify the releases](#verify-the-seq2neo-releases)
before comparing arms. Formal Seq2Neo training and calibration remain on hold.

## Find the files

The dataset catalog is
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets`.
Start at `model-inputs-v5/INDEX.json`. The inventory in
`operations/model-inputs-v5_checks/vcfs.tsv` lists each VCF, tabix
index, BED, role, fold, class counts and hashes. `vcfs.json` provides
the same records by group. Resolve the file paths under `model-inputs-v5/`.

| Group | VCFs | Germline | Somatic | File pattern |
| --- | ---: | ---: | ---: | --- |
| `castle_dna` | 76 | 13,161,892 | 220,240 | `castle/<line>/<chrom>/truth.vcf.gz` |
| `seq2neo_train` | 29 | 607,973 | 9,116 | `seq2neo/train/<donor>.vcf.gz` |
| `seq2neo_report_only` | 7 | 7,139 | 85 | `seq2neo/valid/<donor>.vcf.gz` |

Each VCF has a matching `.tbi`. The paths to BAMs and their indexes
are in `castle/manifest.json`, `seq2neo/train.json` and
`seq2neo/valid.json`. The evidence BEDs preserve constraints from the
source data. They do not nominate alleles for training. Candidate
discovery and assignment of Reference labels belong to a later run.

The CASTLE files cover four lines on chr2–20. For a DNA-only experiment,
hold out all chromosomes of one line at a time. Freeze the protocol
before fitting all four lines. For a mixed experiment, pair the eligible
CASTLE partitions with the eligible Seq2Neo training partitions. Each
Seq2Neo donor supplies one VCF for both DNA and RNA. Hold all assay views
of a donor together. The five Seq2Neo folds and the four CASTLE folds
are separate designs. Keep the seven fixed reports out of fitting and
model selection.

The package version is distinct from the Seq2Neo label version. The
builder reads the full CASTLE sources and frozen primary labels in
`model-inputs-v3/development/seq2neo_v5_{train,valid}.json` directly.

### CASTLE

Each line contributes the registered 100× tumor and 50× normal libraries.
Three tumor alignments use the verified recovered copies specified by
`training/public-prep-v3/castle/dataset.json`. Keep those paths. Depth
titrations and repeated tiles of a donor are correlated observations.

| Line | Held-out fold | Germline | Somatic | Somatic non-SNVs |
| --- | ---: | ---: | ---: | ---: |
| H1437 | 0 | 3,263,886 | 68,623 | 2,611 |
| H2009 | 1 | 3,241,166 | 120,338 | 3,562 |
| HCC1937 | 2 | 3,291,403 | 12,922 | 590 |
| HCC1954 | 3 | 3,365,437 | 18,357 | 1,208 |
| Total | | 13,161,892 | 220,240 | 7,971 |

These counts describe provisional labels before candidate generation. Genome labels
start at 13,163,814 Germline and 220,247 Somatic. The builder normalizes
each allele against GRCh38 and checks the full repeat-equivalent span.
For 1,922 Germline and seven Somatic variants the anchor passed, but
the full span crossed an excluded base. No records were removed as
duplicate alleles. All 3,708 review sites stay out of supervision.

Each `castle/<line>/<chrom>/` directory contains the original discovery
territory in coordinate order in `discovery.bed`, two variant classes in `truth.vcf.gz`,
Reference-eligible runs in `reference.bed.gz` and the union of those
runs with positive REF spans in `confident.bed.gz`. The three compressed
files have tabix indexes. Discovery covers 8,644,208,369 bases summed
across lines. Reference eligibility covers 8,606,832,825. Neither is a
count of training examples.

The public BED files contain 1,782 places where a row starts before the
previous row. CVC sorts intervals internally. Other readers can reject
these files. The builder sorts each line and chromosome while preserving
all 1,503,575 disjoint intervals. `order-check.json` compares them with
the first build and checks that the 607 other files retain their hashes.

The [older formal candidate VCFs](EVOSOMATIC_CASTLE_DATASET_SETTINGS.md)
contain 72,342,062 concrete alleles, including 68,209,720 Reference,
3,912,375 Germline and 219,967 Somatic. Applying the new supervision
rules to each historical allele reproduced all 72,342,062 labels.
This checks label continuity. New nomination can change the roster.
Do not use them to seed this version. The one-million-row demo and the
100,400-row sample also stay outside the release.

### Seq2Neo

**Keep Seq2Neo in development.** The private label audit under the dataset
catalog at `operations/seq2neo-label-audit-20261227/REPORT.md` covers all
624,313 released positives. At low depth, both ALT ends came from one
overlapping pair in 746 of 8,741 training Somatic SNVs. No training
Germline or historical reviewed Reference SNV met the same test. Earlier
models gained false positives in this group on SEQC2 WES. The audit
recommends holding Seq2Neo-only training and formal mixed training with
these labels pending review. It leaves the VCFs, split and eligibility
unchanged. Missing Germline labels remain unknown.

**Decision on 2026-12-28.** The false-positive level in the
[DNA-only replay](EVOSOMATIC_SEQ2NEO_V3.md#did-v3-reduce-false-positives-when-training-with-castle)
is acceptable for moving to paired DNA and RNA evaluation. Keep the v3
filters unchanged. The replay used no RNA features, so the effect of RNA
remains unmeasured. Compare false positives at matched sensitivity with
the same labels, donors, and evaluation regions in both arms.

For new paired development comparisons, use the
[shared v3 labels](EVOSOMATIC_SEQ2NEO_V3.md#which-manifest-to-use) with CASTLE.
They retain 564,771 Germline and 4,584 Somatic observations. Use identical
labels for the DNA control and the paired DNA and RNA arm. The separate
RNA-assisted manifest adds 20 Germline and 30 Somatic observations.
Use it only in a separate sensitivity experiment. Never pool the manifests.
The versioned subset leaves this v5 inventory and its training hold unchanged.

Keep CASTLE alone and CASTLE with the
[Seq2Neo mixed HQ v2 subset](EVOSOMATIC_SEQ2NEO_MIXED_HQ.md#what-to-use)
as controls. V2 keeps 498,142 Germline and 4,383 Somatic positives across all 29 training
donors. Keep withheld observations unknown. Apply the broader
`reference_exclusion_bed` only to future negatives. It covers every original
positive, including all retained labels. In the [historical DNA replay](EVOSOMATIC_SEQ2NEO_MIXED_HQ.md#did-false-positives-fall-in-the-historical-experiment),
false positives fell alongside a loss of weak true calls. Keep formal training
and calibration on hold.

The September approval covers the exact selected weak labels in
`seq2neo_separated_three_class_v2_cohort63_20260921`. Its
`cohort63_handoff_tools_20260921/RELEASE_APPROVAL.json` explains why the
review files still contain `TRAINING_ELIGIBLE=NO`. Those original markers
and `THREE_CLASS_POLICY=separated_three_class_v2` are preserved. The
approval applies only to the hash-bound selection, which excludes 3,464
quarantined Somatic records. It does not certify genotypes or approve a new
calibration protocol.

`approval.json` acknowledges release
`seq2neo_separated_three_class_v2_cohort63_20260921`. The approval, TSV,
Parquet, two pool manifests and verification report matched their pinned
digests. The 36 active donors' DNA and original RNA paths resolved to the
same files as in that release. Before capture filtering, all 5,761,303
active primary rows matched the approved rows on their assigned chromosomes
by donor, position, REF, ALT and class. No extra or missing rows were found.
Individual label comparisons excluded withheld donors.

The [source inventory](DATASET_INVENTORY.md) describes 66 manifest rows,
of which 63 entered the workflow release. The later donor and assay audit
narrows the September pool further.

| September role | Current use | Entries |
| --- | --- | ---: |
| Train pool | Training | 29 |
| Train pool | Fixed report | 7 |
| Train pool | Historical chr1 tests with labels withheld | 2 |
| Train pool | Alias 7, identity 1, mixed history 5, outside test roster 5, QC 2 | 20 |
| Reserved | Legacy exclusion | 5 |
| Total | | 63 |

`seq2neo/cohort.json` records the reason and role for each one-based data
row of `manifests/workflow63.tsv`. The 13 sealed confirmation groups are a
separate restriction. Keep them sealed. The active roster inherits the
retrospective development scope of `training/seq2neo_v4.1`. Only its
`train` role is eligible for development fitting. Calibration remains
`HOLD`. Preparing this derivative grants no new formal fit approval.

| Split | Primary Germline | Primary Somatic | Captured Germline | Captured Somatic | Reviewed negative keys |
| --- | ---: | ---: | ---: | ---: | ---: |
| Train | 608,202 | 9,117 | 607,973 | 9,116 | 5,059,101 |
| Report | 7,140 | 85 | 7,139 | 85 | 77,191 |

The [primary-only label policy](EVOSOMATIC_SEQ2NEO_LABEL_REFINEMENT.md)
withholds 578,310 training supplement rows and 7,370 report rows. Capture
requires the complete REF within a single merged interval. That excludes
230 training variants and one report variant. A clipped indel is ineligible.
All 5,136,759 static Reference rows stay out of the seed VCFs. The original
evidence sidecars omit another 463 training and four report keys that overlap
positives, including positive bases outside the retained truth set.
The remaining keys are eligible only after DNA discovery.

The independent check recorded in `source-checks.json` streamed all 5,676,883
training and 84,420 report rows from their frozen primary sources.
It reconciled the positive VCFs, negative evidence, capture exclusions,
and tabix reads by exact allele. Counts below use the captured records.

| Training fold | Donors | Captured Germline | Captured Somatic | Reviewed negative keys |
| --- | ---: | ---: | ---: | ---: |
| 0 | 6 | 121,796 | 1,701 | 1,113,856 |
| 1 | 6 | 126,591 | 1,466 | 667,018 |
| 2 | 6 | 126,141 | 2,505 | 1,686,618 |
| 3 | 6 | 129,210 | 2,031 | 987,170 |
| 4 | 5 | 104,235 | 1,413 | 604,439 |

The captured variants have the following representations. Three training
Germline indels exceed 64 bases of length change. The two report-only
Somatic deletions provide too little evidence to estimate indel performance
reliably. Keep insertion and deletion results separate in future reports.

| Split and class | SNVs | Insertions | Deletions |
| --- | ---: | ---: | ---: |
| Train Germline | 565,469 | 23,065 | 19,439 |
| Train Somatic | 8,741 | 134 | 241 |
| Report Germline | 6,719 | 227 | 193 |
| Report Somatic | 83 | 0 | 2 |

Keep normal and tumor DNA unchanged. The split-specific RNA alignments
under `alignments/seq2neo_star_v1` use the pinned STAR mapping-quality
policy. Only confirmed STAR reads with integer `NH=1` and MAPQ 255 change
to MAPQ 60. The manifests retain the original RNA paths and normalization
receipts. No RNA support requirement gates admission. A donor with little
RNA coverage still contributes DNA evidence.

`label_counts.json` in the checks directory gives these counts per
fold and reports the RNA record totals separately. Of 5,200,081,295
training RNA alignment records, 3,782,534,063 received the MAPQ
conversion. The report split has 37,235,231 conversions among 321,880,687
records. Each count refers to an alignment record, so it cannot be
interpreted as the number of variants with RNA support.

## Checks and future candidate generation

`operations/model-inputs-v5_checks/INDEX.json` binds the dataset to the
source checks, donor approval, hashes and VCF inventory. The publisher
read every row through tabix and checked its PASS status, single ALT,
class and per-file totals. It counted **14,006,445** variants across
all 112 VCFs. Of these, 7,224 belong to the fixed report. The published
inventory matches the independently assembled staging table byte for
byte. All 684 dataset files and 24 verification files passed readback.

| Published file relative to the catalog | SHA-256 |
| --- | --- |
| `model-inputs-v5/INDEX.json` | `79c55071d6d8cf4888e613464e78452b903a258cb2287526ed2fb0029ace18de` |
| `operations/model-inputs-v5_checks/INDEX.json` | `632a9be4bd4a176639311ab644101b9d1a4c83e14fe4c223799e00604f2a3fdc` |
| `operations/model-inputs-v5_checks/vcfs.tsv` | `8ac5481d74efa6a3f86f1f7a3916e11b752b5045421f87cf3932d4ae4dd1e4f1` |
| `operations/model-inputs-v5_checks/vcfs.json` | `7057cfabbfb262d8c12b25891cf95695eacb56ca91d60bf60b2ac246cbd4375f` |

The BAM audit checked all 116 active alignments and their indexes across 1,847
alignment–chromosome pairs. The 1,644,597,746,757 active bytes and
338,183,713,170 bytes in 36 original RNA files matched source receipts.
`order-check.json` connects the original source audit to the final BED
ordering. `verified-bams.json` and `original-rna.json` retain the individual
checksums.

Herdr located `candidate_vcf` on `core-optimization` at
`82c5f31e42734be4e9ab7ec4a834f252de0d296d`. Its TRAIN path combines
positive VCF seeds with tumor DNA discovery. CALL uses tumor DNA
discovery without reading truth. Keep TRAIN-only positives and the full
truth denominator for recall. For future Reference supervision, require
a permitted CASTLE span or exact reviewed Seq2Neo allele. Do not turn a
masked observation or an unseen allele into a negative. These rules
describe later processing. This release supplies no candidate outputs
or CVC run configurations.

A preliminary mixed smoke test on chr20 hit the 10,000-read traversal
limit near a four-base Somatic insertion. A higher limit let that
interval finish. The full-cohort depth limit remains open for the later
candidate generation step. The three long Germline indels also remain
in the VCFs for downstream accounting.

## Why the full version differs from the experiment

The Herdr session for `EvoSomatic_Pileup`, tab `model_fork`, was on
`integration/continuous-bottleneck-validation`. It informed the choices
below. Its 35-panel replay never determines which donors or chromosomes
belong to the full release.

| Observation | Decision |
| --- | --- |
| In the [R17 evidence review](EVOSOMATIC_MODEL_INPUTS_V4.md#dna-control) at `093849df`, SEQC2 WES supplied 6.6% of weak SNVs and 66.7% of weak Somatic SNVs in the earlier experiment. | Keep the formal source counts intact. Report by donor and assay. Do not impose the pilot's class mix or use SEQC2 for formal fitting. |
| In the [matched WGS comparison](EVOSOMATIC_MODEL_INPUTS_V4.md#matched-wgs-comparison), B4096 indel F1 was 0.5455 versus DeepSomatic 0.9091 on Hs578T chr1. On HG008 chr1 it was 0.3514 versus 0.2609. Changing the HG008 truth set could reverse the ranking. | Keep donor, truth release and callable mask with every metric. Keep the transfer donors outside fitting. Treat R17 depth comparisons as separate arms. |
| The [candidate integration check](EVOSOMATIC_MODEL_INPUTS_V4.md#candidate-generation) retained 136 of 151 SEQC2 chr1 PASS alleles while reducing 23,963 candidates to 16,827 at default thresholds. Independent TRAIN discovery matched 121. Truth seeding supplied 30 more. | Retain TRAIN-only positives. Measure CALL without truth seeding. Report both discovery recall and end-to-end recall. |

The completed R17 comparison kept the R16 control and Full template
inputs. Neither depth addition produced a repeatable gain for weak SNVs
or indels. The 30× addition increased false positives on all three WGS
panels. At 90×, 98 of the 99 weak SNV positives seen at 30× had at
least four tumor ALT templates. These repeated libraries count once per
donor. The two repaired 90× tumor BAMs for H1437 and H2009 belong to
R17. The v5 manifest retains the verified 100× tumor and 50× normal
libraries for all four lines.

For the underlying comparisons and recovery checks, see
`EvoSomatic_Pileup/docs/experiments/2026-12-27-round17-depth-and-template-content.md`
at `fe3cd24ae5755b5111c9c4dd29279dbfa48ac710`. The results concern
DNA-only experiments. They do not establish performance on Seq2Neo.

Hs578T, HG008, its p21 library, HG009, SEQC2 WGS_IL and WES_LL do not
enter the training groups. Preserve the published evaluation masks. Using
SEQC2 WES for past development limits what its scores establish about
generalization. HCC1954 was validation in R16 and the R17 depth design.
It participates as a registered fold in this four-line source. It cannot
be described as an independent test of a fit that used it. Unlabeled
cohorts and incomplete downloads supply no supervised examples.

## Verify the Seq2Neo releases

Run these read-only checks from the pipeline root in the project environment.
Use this block for both versions. The original v2 report runs its checks
independently, so a successful final checksum can hide an earlier error.
The first command checks the v3 index and partition, the indexed VCFs and
exclusion masks for both selections, and continuity with v2. The second
checks the v2 control. Both should report 29 donors. The final two checks
verify the published audit files against their pinned checksum lists.

```bash
set -euo pipefail
catalog=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets
.venv/bin/python -m scripts.verify_seq2neo_v3 "$catalog" \
  03d93c15a1526f05f8752858e628436c0f936591115dfd6def467e2e48d3d347 \
  6a61a582149909b9469a26e85936ff1a56127b08b7dce550ef21397c204a0ef7
.venv/bin/python -m scripts.verify_seq2neo_refinement "$catalog"
(
  cd "$catalog/operations/seq2neo-mixed-hq-v3_checks"
  echo 'acb4f732fb3a308043fc797e940d2073ca7d18153d111e62e7e72dc2a6a21152  SHA256SUMS' | sha256sum --check --strict --quiet
  sha256sum --check --strict --quiet SHA256SUMS
)
(
  cd "$catalog/operations/seq2neo-mixed-hq-v2_checks"
  echo 'c8d249b339ee2123ff959ef6a9120f769039a919032d9a0f3b68bce2d51b9f2e  SHA256SUMS' | sha256sum --check --strict --quiet
  sha256sum --check --strict --quiet SHA256SUMS
)
```

Use `training/seq2neo-mixed-hq-v3/seq2neo/train.json` for the matched
comparison. Its sibling `train.rna-assisted.json` includes every shared
label and 50 additional observations. Use it only for sensitivity analysis.

## Reproduction

The [builder](../scripts/evosomatic_formal.py) verifies the reference,
capture, CASTLE sources and protected-label code. The
[roster check](../scripts/evosomatic_formal_roster.py) pins all 63 entries
and the later selection. The [manifest writer](../scripts/evosomatic_formal_manifest.py)
validates the VCFs, tabix files, BEDs and split roles without running CVC.

Use the project's managed CPU environment from the main checkout.
`OUT` is an existing private scratch directory on a mounted volume.
Use the worker's resource grant for `WORKERS`. Choose unused output paths.

```bash
set -euo pipefail
umask 077
D=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets
CAPTURE=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/intervals/ukb.pad50.broad.pad50.union.bed
: "${OUT:?set OUT to a private staging directory}" "${WORKERS:?set WORKERS to the worker grant}"
[[ "$OUT" = /* && -d "$OUT" && ! -e "$OUT/model-inputs-v5" && ! -L "$OUT/model-inputs-v5" ]]
[[ ! -e "$OUT/vcfs.json" && ! -L "$OUT/vcfs.json" ]]
.venv/bin/python -m scripts.evosomatic_formal "$D" "$CAPTURE" "$OUT/model-inputs-v5" --workers "$WORKERS"
.venv/bin/python "$D/model-inputs-v3/ops/verify_dataset_artifacts.py" "$OUT/model-inputs-v5"
.venv/bin/python -m scripts.evosomatic_formal_manifest "$OUT/model-inputs-v5" "$OUT/vcfs.json"
```

| Pinned input | SHA-256 |
| --- | --- |
| GRCh38 `Homo_sapiens_assembly38.fasta` | `93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564` |
| GRCh38 FASTA index | `edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b` |
| Capture BED | `5ed0875f4c1333d2e40131666b08b485f1f4ea17639b106dc9180d9759896616` |
| CASTLE source manifest | `8cb15af3a749ce0767e3a758a04d3ce346046f79c8f147e45db69cce886ca7b6` |
| September approval sidecar | `ce21605f5bbc24f2166b36010637c6fdbbf83be7c900b60facb5b6dbf6ad6f80` |
| Seq2Neo donor selection | `9ae46358b9db5bd6ae196b39772ddf50d2485dcfc925c0a466f275c528614f04` |
| Seq2Neo primary train manifest | `6ceeb89337bbbb81ca0ae20d65212142549added8ce9b5bf7f7029e8767f6917` |
| Seq2Neo primary report manifest | `fafabcb157397859145a35cfdc518d35d4e76a36cfed0da720207e325b95dca6` |
| RNA quality policy | `8dca61464dd3ba414a8f6e329a52c3042fb300fe1b6ddfda655c312b18286a90` |
