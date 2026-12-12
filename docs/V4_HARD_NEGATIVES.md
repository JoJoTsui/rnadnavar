# Audit supplementary hard negatives in EvoSomatic v4

RNA-V4-BIAS-1212 adds an opt-in supplement for a binary somatic objective.
The default pipeline and released VCFs stay unchanged. Never train on the
audit file. Use a training file only when the manifest names one.

## What the audit measures

The [review exporter](../examples/seq2neo/scripts/build_v2_model_review_bridge.py)
produces primary labels. The December release adds caller-derived weak labels.
The archived union script gives primary records precedence. Its replay
instructions refer to v2, so this audit reads the actual v4 pre-F2 and
post-F2 supplements and the primary and unified VCFs. It requires exact
sample, contig, position, REF and ALT matches. It rejects changed labels,
missing QC alleles, primary overlap and any difference other than removing
supplementary Reference sites with at least two tumor ALT fragments.

This selection can remove difficult negatives and real somatic variants.
The two additional false positives reported for 4060 came from primary review
Reference labels. They remain in the primary set. This audit cannot estimate
the effect on precision or explain those errors.

## Reproduce the bounded audit

Run from the repository root with the locked Python dependencies. Use a fresh
output directory. The release argument points to the parent of `dataset_v4`.
The records directory must contain the pinned historical identity and
reservation JSON files from the EvoSomatic candidate-site worktree.

```bash
set -euo pipefail
base=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu
records=/t9k/mnt/joey/SHELL/.herdr/worktrees/EvoSomatic_Pileup-candidate-site-features/records
handoff="$base/pipeline/rnadnavar-results/examples/seq2neo/output_three_class_v2_20260919/handoff_review_20260921"
out=.artifacts/RNA-V4-BIAS-1212/replay/PRJNA298376_4060.chr19-1-5000000
.venv/bin/python bin/build_v4_hard_negatives.py \
  --release "$base/work/EvoSomatic_unified_candidates_20261207" \
  --records "$records" --handoff "$handoff/cohort63.review.tsv" \
  --fasta "$base/bio_db/references/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta" \
  --sample PRJNA298376_4060 --region chr19:1-5000000 --output "$out"
(cd "$out" && sha256sum -c SHA256SUMS)
```

Intervals use 1-based inclusive coordinates. Only the 51 representatives in
the [v4 subset record](../records/2026-12-08-evosomatic-dataset-subsets/README.md)
can enter. The generator joins all seven alias pairs, including 4096/4069.
Every member must belong to the historical train split and the local train
pool. It rejects chr1, chr21, chr22, unknown contigs, reserved pools and the
13 sealed confirmation groups before opening sample-level evidence.
Never concatenate overlapping intervals for a donor.

## Evidence and exclusions

Each audit row preserves the original FILTER, pre-F2 fragment counts and
reason for the decision. For SNVs, the script fetches DNA caller records
and recounts paired tumor and normal DNA by read group and query name.
It excludes improper pairs, secondary, supplementary, duplicate and QC-failed
reads. Overlapping mates count once. Disagreeing mates count as other.
Template identity is an approximation without molecule identifiers.

The recount uses MAPQ and base quality of at least 20 without BAQ. It records
ALT counts before quality filtering, after MAPQ and after both filters.
Missing coverage cannot establish absence. Require 20 usable templates per
DNA sample, two tumor ALT templates and no other allele. The only resolved
stratum in this version is one RefCall with caller DP at least 20 and AD ALT
equal to two. Other caller combinations and non-SNVs stay in the audit.
The released VCF lacks a per-site sampling bucket, so this is a reconstruction.

## Add independent evidence

Omit both optional files for an audit. For an export, pass `--assay` and
`--reviews` together. Both JSON documents must identify the same `sample_id`,
`build` of `GRCh38`, `purpose` of `training_only` and `used_for_evaluation`
of `false`. Never use benchmark truth, validation outcomes, model scores
or another analysis of the discovery BAMs as the independent assay. The
producer must establish specimen identity and assay independence. Hashes
establish file identity alone.

- The assay follows the [paired DNA evidence contract](NEGATIVE_LABEL_EVIDENCE_GATE.md).
  Bind `vcf_sha256` to the exact pre-F2 supplement. Supply `thresholds` with
  MAPQ and BQ at least 20, BAQ true, flag_filter 3844, ignore_overlaps and
  ignore_orphans true. Each entry in `results` needs a `site` array ordered
  chrom, position, REF, ALT and `normal` and `tumor` objects with integer
  depth, ref, alt and other counts. If supplied, `class` must match the
  original pre-F2 `Reference` label. The audit preserves an assay's
  `context_review` as `assay_context_review` for each reviewed site.
  Any supplied value other than `clear`, including null, withholds the site
  even if the separate review approves it.
- The review uses schema `v4-independent-review-v1`, `independent_paired_dna`
  true and `assay_sha256` bound to the assay file. Each reviewed `site` in
  `results` needs an explicit `decision` and `context_review` of `clear`.
  A `confirmed_artifact` requires independent zero ALT and zero other counts
  at depth at least 299 in each DNA sample, plus no discovery normal ALT.
  A `confirmed_germline` requires concordant germline support in both the
  discovery recount and independent evidence. Unresolved sites are withheld.

The manifest records SHA-256 digests of source files, the reference interval,
alignment indexes and the fetched SAM records including headers. It does
not hash entire BAMs or the entire FASTA. A stale index timestamp warrants
verification before reuse. No genotype concordance check is implied.
Only supported rows enter `hard_negatives.jsonl` with `binary_somatic_target`
zero. The target does not change the three-class label.

## Training-slice result on 2026-12-12

These numbers describe the frozen historical gate. A [subsequent recount](EVOSOMATIC_GC_PILOT.md#historical-sensitivity-checks)
found missing coverage at the first position of each 100 kb pileup block.
Replaying the archived gate exactly reproduces that omission. Zero reported
fragments at those positions cannot establish absence of ALT support.

For PRJNA298376_4060 on GRCh38 chr19 bases 1 through 5,000,000, the
supplement went from 278 to 179 alleles. All 126 Germline labels remained.
Reference went from 152 to 53. The final union contained all 3,301 primary
alleles plus the 179 retained supplementary alleles.

Of 99 removals, 35 needed haplotype review. All 64 SNVs had two or more
tumor ALT templates before quality filtering. MAPQ retained 61. Base quality
left one, with conflicting evidence and an unresolved caller stratum.
The other 63 were RefCall sites. Normal ALT was observed at 29 SNVs.
The tumor index predates its BAM. These counts describe one interval.

The tracking records and handoff identified 31 eligible representative
groups. Each representative had one recorded normal DNA run. The two
train-only alias pairs, 3978 and 3995, had distinct run IDs and FASTQ
checksums. Their paired BAMs had no shared read-one signatures in the first
250 kb of chr19 when comparing start, mate start, CIGAR, sequence and base
qualities. Different read signatures do not establish independent library
preparation or matching tumor specimens. Neither pair supplies a review
for 4060. Treat the aliases as members of their original groups.

The tracked evidence inventory describes the three discovery callers.
The coverage summary records depth. The v5 training binding records features.
None of these supplies an independent paired assay with allele-level
adjudication. No tested SNV met the discovery criteria even before that
requirement. The v2 audit manifest therefore has a null `training_input`.
The v1 files were damaged during a storage failure. Use the v2 directory
and verify `SHA256SUMS` before reading it.
