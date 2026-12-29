# EvoSomatic DNA and Seq2Neo mixed inputs

This 26 December 2026 snapshot reproduces the pilot. For current work,
use the [full VCF inventory](EVOSOMATIC_FORMAL_INPUTS.md) and
[paired Seq2Neo v3 labels](EVOSOMATIC_SEQ2NEO_V3.md).

To reproduce the pilot, start with the
[Seq2Neo split](#seq2neo-v6-development-inputs) for mixed development
or the [DNA control](#dna-control) to reproduce the R16 roster. See
[candidate generation](#candidate-generation) before using TRAIN labels.

The GRCh38 package `model-inputs-v4` separates the **DNA roster used in
R16** from the **Seq2Neo v6 variant labels for mixed development**. A roster
counts eligible CALL alleles after masking. A truth VCF counts source alleles
before candidate generation. Never add these denominators or treat an
unmatched allele as a negative.

The dataset root is
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets`.
Use `model-inputs-v4/INDEX.json` for relative paths and SHA-256 digests.
All VCF positions are one-based. BED intervals are zero-based and half-open.
The version contains no tensors, features, checkpoints or weights. Keep
[the v5 source](EVOSOMATIC_SEQ2NEO_LABEL_REFINEMENT.md), v4.1 and earlier
packages frozen.

## DNA control

Herdr workspace `EvoSomatic_Pileup`, tab `model_fork` (`wF:t8`, pane
`wF:p8`) was on
`integration/continuous-bottleneck-validation`. The snapshot uses the
completed R15 expanded roster and R16 evaluation. The model repository
records the assembly in
`51d3b975`, the R16 evaluation in `129daaa9` and the experiment report
in `453441ad`. The package pins the input manifest and score table
independently of that moving branch. All three benchmark panels have
informed model development.

`dna_only/manifest.json` maps 14 training parts and two validation parts
to 35 discovery panels. The WES parts have a panel per chromosome.
`dna_only/inputs/<panel>/` contains the original BED, Germline and
Somatic truth VCF and tabix index. The manifest keeps source BAM paths,
indexes and discovery receipts. Repeated panels from the same donor
are not independent samples.

The 32 training panels contain 408,239 Germline and 10,880 Somatic
records before discovery. The three validation panels contain 14,819
and 106 respectively. Those 434,044 records count panel occurrences,
including repeat observations of loci.

Each compressed TSV preserves post-mask donor, allele, class and original
row order. Concatenate the 14 training files in the manifest's `train_order`
before shuffling. Sorting the filenames changes the training batches.
These are replay labels. Never use the TSV as nomination input.

| Training source | Reference | Germline | Somatic | Somatic indels | Weak somatic SNVs |
| --- | ---: | ---: | ---: | ---: | ---: |
| CASTLE H1437 | 518,809 | 50,205 | 2,481 | 83 | 50 |
| CASTLE H2009 | 565,043 | 53,127 | 7,285 | 245 | 37 |
| CASTLE HCC1937 | 69,465 | 2,687 | 46 | 3 | 0 |
| SEQC2 WES_LL | 73,966 | 16,459 | 875 | 26 | 174 |
| Total | 1,227,283 | 122,478 | 10,687 | 357 | 261 |

The last two columns are subsets of Somatic from the R15 evidence
report, `docs/experiments/2026-12-25-round15-batch-and-evidence.md`
in the model repository. A weak SNV has fewer than four tumor ALT templates.

The 1,360,448 rows comprise R9 natural CASTLE (230,264), R10 WES
(91,300), R11 titrations (82,826) and R15 additional CASTLE tiles
(956,058). Keep `Low1437` and `Low2009` from R11. Exclude the alternative
`Low` and `Indel` cohorts. The source audits exclude 75,921 unknowns,
including 10,212 WES rows removed before the training loader. The two
validation sets are HCC1954 (126,687 labeled rows) and WES_LL chr21 and
chr22 (3,970). Both validation sets omit unknown labels, 3,908 and 201
respectively. The WES validation score also omits four missed SNVs.
WES_LL chr2 through chr20 train the model. Its chr1 comparison shares
the specimen. Hs578T and HG008 are donor-transfer panels.

R16 initializes the DNA model with seed 1212. Each row order uses one
NumPy `default_rng` stream for ten successive permutations, one per epoch.
Each supervised row appears once per epoch, including the last partial
batch. All three classes have equal loss weights.
The decision is direct three-class argmax. R16 uses neither RNA nor
Seq2Neo. Preserve the observed distribution. H2009 supplies 7,285 of
10,687 somatic labels.

The R17 evidence review (`093849df`, `docs/model/2026-12-26-round17-evidence-review.md`)
retains that control. SEQC2 WES supplies 68,017 of 1,030,268 weak
training SNVs (6.6%) but 174 of their 261 Somatic labels (66.7%).
The other 87 are among 962,251 weak CASTLE rows. HCC1954 validation
has zero weak Somatic SNVs. WES validation has seven.

On the matched WGS panels B1024 recovered 14, 15 and 16 of the 50
admitted weak SNV targets. DeepSomatic recovered 29. Another 31 SNV
targets lacked an exact candidate and remain in the overall recall
denominator. The review prioritizes independent WGS donors and paired
depth comparisons. Keep SEQC2 fixed, use one depth per locus in each
comparison arm and retain all admitted classes together. The Seq2Neo
WES and RNA files do not supply the independent WGS comparison.
The new proposal has no R17 training result in this snapshot.

### Benchmark evidence

The table gives median SNV and indel F1 over row orders 1212, 1213 and
1214 with fixed initialization. The source is
`EvoSomatic_Pileup/.artifacts/round16-dna-v1/metrics.tsv`.
`r16_metrics.json` records its hash and the two controls. The six run
receipts agree on the initial weights and match the row order for each
seed across both batch sizes. The benchmark
panels include missed truth outside the candidate set. Development scores
only cover labeled candidates.

| Panel | B1024 SNV | B1024 indel | B4096 SNV | B4096 indel |
| --- | ---: | ---: | ---: | ---: |
| HCC1954 | 1.0000 | 0.8889 | 0.9919 | 0.8889 |
| WES_LL chr21 and chr22 | 0.8657 | 1.0000 | 0.8788 | 1.0000 |
| WES_LL chr1 | 0.8889 | 0.8333 | 0.8830 | 0.9091 |
| Hs578T chr2 | 0.7650 | 0.5455 | 0.7793 | 0.5455 |
| HG008 chr2 | 0.9045 | 0.4364 | 0.8987 | 0.4505 |

R16 names B1024 as its accuracy control and B4096 as its speed control.
Archived DeepSomatic WES 1.9.0 scored 0.8848 and 0.8000 on chr1.
B1024 SNV F1 ranged from 0.8839 to 0.8939. Only six truth indels contribute.
The three orders do not measure between-donor variation. These scores
cannot establish a gain for the new selector or for RNA.

The follow-up R16 archive check reproduced 480 metric rows from saved
results. Its receipt at `EvoSomatic_Pileup/.artifacts/round16-transfer-v1/history.json`
identifies the same metrics file. A 27-base REF crossed a gap between
two BED intervals. Requiring the full REF in one interval reproduced
the scored records without changing the published scores. The Seq2Neo
projection applies that same containment rule.

### Matched WGS comparison

The R16 transfer audit in `1ae5726b` used the same 14 training parts
and two validation parts. It added chr1 for each transfer donor and
compared the frozen DNA models to DeepSomatic WGS on matched intervals.
Each F1 pair below lists SNVs first and indels second. The two model
columns use three-order medians. DeepSomatic ran once per panel. The
primary truth is CASTLE multicancer v2 for Hs578T and the GRCh38
GIAB v0.3 draft truncal benchmark for HG008.

| Panel | Truth SNVs / indels | B1024 | B4096 | DeepSomatic WGS |
| --- | ---: | ---: | ---: | ---: |
| Hs578T chr1 | 123 / 6 | 0.8297 / 0.3636 | 0.8496 / 0.5455 | 0.8584 / 0.9091 |
| Hs578T chr2 | 120 / 11 | 0.7650 / 0.5455 | 0.7793 / 0.5455 | 0.8440 / 0.8182 |
| HG008 chr1 | 56 / 60 | 0.9286 / 0.3333 | 0.9369 / 0.3514 | 0.9369 / 0.2609 |
| HG008 chr2 | 79 / 84 | 0.9045 / 0.4364 | 0.8987 / 0.4505 | 0.9125 / 0.4037 |

Both controls trail DeepSomatic on Hs578T indels and lead on HG008
indels against the primary truth. Hs578T has only 17 truth indels
across both panels. Neither transfer donor enters training.

**Changing the truth set reversed the HG008 ranking.** On the same
orthogonal-tools mask with the same calls, B4096 indel F1 was 0.6053
against GIAB v0.4 (53 truth indels) and 0.7556 against the CASTLE
orthogonal-tools truth (22). DeepSomatic scored 0.5600 and 0.8182.
All 18 frozen runs crossed the baseline in the same direction. Keep
the donor, mask and label source with every score. This is also why
the mixed preparation does not convert unreviewed alleles to negatives.

The source is `EvoSomatic_Pileup/.artifacts/round16-transfer-v1/metrics.tsv`.
The check in `operations/model-inputs-v4_checks/source/transfer_summary.py`
recomputes precision from query TP and FP and recall from truth TP and FN
for all 152 rows. Its JSON summary includes the other four experimental
arms, which used the smaller context cohort.
`target_sensitivity.py` in the same directory checks the 608 additional
rows in `release/metrics.tsv` from `a567a37c`. It sums counts across
chromosomes within donor and order before calculating F1 and taking
the median.

## Seq2Neo v6 development inputs

The fixed source is `model-inputs-v3/development/seq2neo_v5_{train,valid}.json`.
The positive VCFs preserve every reviewed Germline and Somatic allele.
The class moves from FILTER into lowercase `INFO/DS_LABEL`. CVC needs
`FILTER=PASS` to read it. The original `TRAINING_ELIGIBLE=NO` and
`THREE_CLASS_POLICY=separated_three_class_v2` remain on every row.
These are workflow pseudo-labels. The conversion grants no new approval.

| Manifest | Donors | Chromosomes | Germline | Somatic | Reference rows omitted | Supplement withheld |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| `seq2neo/train.json` | 29 | chr2 through chr20 | 608,202 | 9,117 | 5,059,564 | 578,310 |
| `seq2neo/valid.json` | 7 | chr21 and chr22 | 7,140 | 85 | 77,195 | 7,370 |

Use the five existing donor folds for development. Somatic counts range
from 54 to 494 per training donor. Report each fold separately as well
as the pooled result. These counts precede capture and candidate selection.

| Fold | Donors | Germline | Somatic |
| --- | ---: | ---: | ---: |
| 0 | 6 | 121,850 | 1,702 |
| 1 | 6 | 126,644 | 1,466 |
| 2 | 6 | 126,184 | 2,505 |
| 3 | 6 | 129,267 | 2,031 |
| 4 | 5 | 104,257 | 1,413 |

The seven validation donors remain report-only. Historical chr1 test
labels, the 13 reserved groups and unlabeled cohorts are outside the
release. Calibration stays on hold. Eligibility requires the full REF
inside the supplied BED.
The split BEDs come from the existing padded union in
`examples/seq2neo/seq2neo.shared.config`. Capture alone provides no
evidence that an absent allele is Reference.

Full-REF containment retains 624,313 of 624,544 source variants. All
231 exclusions are non-SNVs, including one training Somatic record.
The VCFs preserve them for auditing. They stay out of the loss.
The following counts come from the indexed readback in
`statistics.json`. An SNV has one REF base and one ALT base.

| Split and filter | Germline SNVs | Other Germline | Somatic SNVs | Other Somatic | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Training source | 565,469 | 42,733 | 8,741 | 376 | 617,319 |
| Training inside capture | 565,469 | 42,504 | 8,741 | 375 | 617,089 |
| Validation source | 6,719 | 421 | 83 | 2 | 7,225 |
| Validation inside capture | 6,719 | 420 | 83 | 2 | 7,224 |

The [v5 label audit](EVOSOMATIC_SEQ2NEO_LABEL_REFINEMENT.md) found that
all 36 source donors had the normal sample first in Mutect2 and Strelka.
The old supplement code read that column as tumor. Correcting both
sample selection and the G7 filter removed 51,261 of 127,420 historical
supplemental Reference SNVs and added 16,333. No supplemental allele
enters v6. In the historical selection comparison, both modes recovered
38 of 43 positives. The mixed model added 12 false positives. This is
why the paired evaluation needs a fixed candidate set and explicit
evidence of RNA support.

### Mixed training boundary

The last mixed comparison in
`EvoSomatic_Pileup/docs/experiments/2026-12-23-round5-v44-formal-castle.md`
used a different roster and selector. It fitted CASTLE DNA first and
froze the DNA branch and head for the RNA residual. The residual used
RNA-covered Seq2Neo examples. The historical run used 384 DNA updates
and 192 RNA updates at batch 768. Its SEQC2 evaluation applied inconsistent
scaling. The follow-up scaling audit counted 1,483 DNA and 1,862 mixed
SNV false positives, and 106 DNA and 188 mixed indel false positives.
That audit reused the checkpoint. It does not validate a new training mix.

For a paired experiment, keep the DNA control fixed. Use identical CALL
keys and labels for the Seq2Neo DNA-only ablation and mixed view.
Attach RNA evidence after DNA nomination. Fit any transform on training
rows alone and apply it unchanged to both evaluation modes. Check that
the RNA continuation preserves DNA-only calls and the zero-RNA fallback.
Report SNVs and indels separately, including missing candidates, unknown
labels, RNA depth and ALT support. No RNA sampling ratio, threshold or
weight is promoted by this release.

### RNA alignment handling

Use `alignments.tumor_rna` for CVC. Each entry points to a new indexed
BAM in `alignments/seq2neo_star_v1`. The manifest keeps the original
`source_tumor_rna` and both DNA paths. CVC treats unavailable MAPQ as
zero for the quality gate. The EvoSomatic `canonical_alignment` rule
maps 255 to 60 only for confirmed unique STAR RNA reads with integer
`NH=1` and verified STAR provenance. All other records keep their
original MAPQ. Each derivative covers only its assigned chromosomes.
The per-donor receipt records input and output provenance, record counts,
changed MAPQs and output hashes. Original BAM hashes come from the
frozen v4.1 receipts.

The 36 new BAMs occupy 169,672,901,508 bytes before indexes. The writer
checked each chromosome against the source index, rebuilt the output
index and read the counts back. Counts describe alignment records.
They include multiple alignments from the same template.

| Split | BAMs | Alignment records | MAPQ 255 changed to 60 |
| --- | ---: | ---: | ---: |
| Training | 29 | 5,200,081,295 | 3,782,534,063 |
| Validation | 7 | 321,880,687 | 37,235,231 |
| Total | 36 | 5,521,961,982 | 3,819,769,294 |

## Candidate generation

Herdr workspace `candidate_vcf` links `core-optimization` at
`/t9k/mnt/joey/SHELL/.codex/worktrees/neo-models/candidate_vcf`.
Use commit `82c5f31e42734be4e9ab7ec4a834f252de0d296d` for the new
configs. The earlier DNA experiment used `99493d9d`. See
`docs/adr/0045-split-training-and-calling-candidate-selection.md` and
`docs/dna-discovery-evidence.md` in the candidate worktree.

| Mode | Min tumor ALT reads | Min SNV fraction | Min indel fraction | Max normal fraction |
| --- | ---: | ---: | ---: | ---: |
| Ordinary paired CALL | 2 | 0.029 | 0.05 | 0.5 |
| CVC TRAIN discovery default | 2 | 0.12 | 0.06 | Disabled |
| Paired development TRAIN override | 2 | 0.029 | 0.05 | 0.5 |

The paired configs use `allele_informative_v1`, template evidence, MAPQ
5, base quality 10 and a maximum indel length of 64. CALL explicitly uses
`tumor_supported` with `wes_half_v1`. Apply the normal bound once.

The candidate worktree's
`docs/experiments/2026-12-25-candidate-integration.md` reports 18,696
SEQC2 chr1 intervals. At the default tumor thresholds, the WES normal
check reduced 23,963 raw candidates to 16,827 and retained the same
136 of 151 publisher PASS alleles. The separate TRAIN discovery run
matched 121. Seeding it with the VCF supplied the remaining 30.
Those 30 do not count toward discovery recall. In 26 test
intervals, turning on random sampling at 0.01 added 286 no-ALT sites
to 50 training examples. The paired release uses concrete ALTs only.

1. Run `cvc-cli candidates` on the truth-free CALL config. Tumor DNA
   nominates alleles. RNA alone cannot add an allele.
2. Run `cvc-cli make-examples` on the TRAIN config. The
   `vcf_plus_discovery` policy allows weak truth-only variants.
   `discovery_absence` can label newly discovered alleles Reference.
   Random no-ALT Reference emission is disabled. The default
   `explicit_truth_only` would leave unmatched variants masked.
3. Check the CVC input hashes, coverage, aligned examples and label masks.
   Join on donor, contig, one-based POS, REF and ALT using
   [`project`](../scripts/seq2neo_cvc.py). Pass the donor's primary v5 VCF,
   CALL keys, unmasked training key and label-ID pairs, and
   `capture_intervals(split_bed)`. Use only labels 0, 1 and 2.
   Keep `None` out of the loss. A training-only positive never expands
   CALL. Never consume the provisional TRAIN labels directly.
4. Require exact reviewed support for a Seq2Neo Reference proposal.
   Veto any overlap with a reviewed positive REF span. Mask unreviewed
   alleles, supplements and competing ALTs. For the older DNA cohort
   retain the original source-specific confidence, raw truth and
   exclusion masks embodied in the frozen roster.

The primary v5 negatives are all SNVs. The conservative projection
therefore supplies no reviewed Reference indels from Seq2Neo. Keep
the DNA indel controls and report discovery misses separately. A
training panel with unreviewed indels masked cannot measure their
false-positive rate.

### Paired verification on all 36 donors

Each donor ran both CVC operations in both modalities on one GRCh38
slice. The pilot intersected the capture BED with `chr2:260000-280000`
for training (9,009 bases) and `chr21:15050000-15070000` for validation
(3,605 bases). Both ranges use BED coordinates. The checker retained
reads overlapping a further 512 bases on either side and used the full
chromosome sequence so that spliced RNA reads could cross the interval.

**All 3,673 CALL keys matched in order between modalities.** Unmasked
TRAIN keys and their class IDs also matched, as did the labels projected
onto CALL. Three TRAIN-only alleles stayed out of CALL. Counts below
use each donor and allele once across the two modalities.

| Split | CALL | Unmasked TRAIN | Proposed Reference | Reviewed Reference | Germline | Somatic | Unknown |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Training | 3,579 | 3,582 | 3,526 | 278 | 52 | 1 | 3,248 |
| Validation | 94 | 94 | 93 | 5 | 1 | 0 | 88 |
| Total | 3,673 | 3,676 | 3,619 | 283 | 53 | 1 | 3,336 |

The last four columns partition CALL. CVC generated the proposed
Reference class during TRAIN. Only 283 of 3,619 proposals had matching
reviewed support. Using every proposal as a negative would have added
3,336 unsupported labels on these slices.

| Split | CALL with RNA depth | CALL with RNA ALT support |
| --- | ---: | ---: |
| Training | 1,995 | 823 |
| Validation | 49 | 12 |
| Total | 2,044 | 835 |

A separate control repeated CALL without intersecting capture for the
fifth training manifest entry on the same 20 kb chr2 span. Changing the
RNA input alone preserved all 177 keys. With the original RNA BAM, no
key had positive RNA depth. After 2,991 STAR MAPQ changes, 139 had
depth and 33 had ALT support. The control overlaps the training pilot
and is excluded from both tables.

The pilot checks candidate identity, labeling and RNA visibility. One
Somatic label cannot establish sensitivity, precision or a mixed-model
gain. Full-capture candidate counts and model scores remain unmeasured.

## Reproduction

Run from the main rnadnavar checkout with its locked environment. Supply
fresh output paths. Use the managed CPU job launcher for large reads.
Use the existing split RNA alignments in the read-only catalog. If you
need to recreate them, run [the RNA writer](../scripts/prepare_seq2neo_rna.py)
in a separate staging catalog with its own `alignments/seq2neo_star_v1`.

```bash
set -euo pipefail
umask 077
work=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work
datasets="$work/EvoSomatic_Datasets"
pileup="$work/EvoSomatic_Pileup"
bed=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/intervals/ukb.pad50.broad.pad50.union.bed
cli=/t9k/mnt/hdd/work/Vax/candidate_vcf/.artifacts/candidate-debug-merge-20261225/core-optimization/cvc-cli
out="${OUT:?set a fresh absolute dataset path}"
configs="${CONFIGS:?set a fresh absolute directory outside the dataset}"
py="$PWD/.venv/bin/python"
test -d "$datasets/alignments/seq2neo_star_v1"
[[ "$out" = /* && ! -e "$out" && ! -L "$out" ]]
[[ "$configs" = /* && ! -e "$configs" && ! -L "$configs" ]]
"$py" -m scripts.evosomatic_inputs "$out" --datasets "$datasets" --artifacts "$pileup/.artifacts" --capture "$bed"
"$py" -m scripts.evosomatic_inputs "$out" --verify
"$py" "$datasets/model-inputs-v3/ops/verify_dataset_artifacts.py" "$out"
"$py" -m scripts.seq2neo_cvc "$out" "$cli" "$configs"
```

The CVC directory is `operations/model-inputs-v4_cvc` under the dataset
root. Each of the 35 DNA panels has a TRAIN and CALL config under
`dna_only/<split>/<panel>/`. Each of the 36 Seq2Neo donors has both
operations for both `dna_only` and `dna_rna` under
`seq2neo/<split>/<sample_id>/`. Use `<modality>.<operation>.json`
with lowercase operation names. The config index binds the binary and
214 config digests. It does not certify a full candidate run.

### Published indexes

Paths below are relative to `EvoSomatic_Datasets`. Check the digest of
each index before following the hashes inside it.

| Index | SHA-256 |
| --- | --- |
| `model-inputs-v4/INDEX.json` | `0ead804d8d4fffc30047eb62776679aab6beb38400e6524361d0662361bd0b37` |
| `operations/model-inputs-v4_cvc/INDEX.json` | `c9f23317ba75726fee68e331ccd4e7bd79221fa1aedf9e0ab6825216eb419d7d` |
| `operations/model-inputs-v4_checks/INDEX.json` | `b1acbe052b496825e893a2b56b66f02c30913d6c946f77995bc89daf10fc97d3` |

The checks directory contains `dataset_policy.json` for all 201 release
files, `config_counts.json` for 70 DNA and 144 Seq2Neo configurations,
`dna_source_counts.json` for the 16 parts, and `paired_slices.json` for
the pilot. The `source/` directory preserves the producer and verification
code, benchmark summaries and hashes of the model and candidate
documents used for the decision. The RNA BAMs and their indexes live
outside the 201 files. Their paths and receipt hashes are in the
Seq2Neo manifests.

To repeat the paired check against the published files, run from the
main checkout on a CPU worker. Set `SCRATCH` to a private directory
with space for a complete chr2 FASTA and the sliced alignments.
This compares the recomputed report to the saved JSON and leaves the
release unchanged.

```bash
set -euo pipefail
umask 077
work=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work
datasets="$work/EvoSomatic_Datasets"
pileup="$work/EvoSomatic_Pileup"
py="$PWD/.venv/bin/python"
cli=/t9k/mnt/hdd/work/Vax/candidate_vcf/.artifacts/candidate-debug-merge-20261225/core-optimization/cvc-cli
checks="$datasets/operations/model-inputs-v4_checks"
scratch="${SCRATCH:?set a writable absolute scratch directory}"
[[ "$scratch" = /* && -d "$scratch" && -w "$scratch" ]]
PYTHONPATH="$checks/source:$pileup" "$py" -B - "$datasets" "$cli" "$scratch" "$pileup" <<'PY'
import json
import sys
from pathlib import Path
from pairs import run

datasets, cli, scratch, pileup = map(Path, sys.argv[1:])
ops = datasets / "operations"
report = run(datasets / "model-inputs-v4", ops / "model-inputs-v4_cvc", cli, scratch, pileup)
saved = json.loads((ops / "model-inputs-v4_checks/paired_slices.json").read_text())
if json.loads(json.dumps(report)) != saved:
    raise SystemExit("Paired pilot differs from the saved report")
print("Paired pilot matched all 36 donors")
PY
```
