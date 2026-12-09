# SEQC2 chr1 demo — FASTQ to final somatic VCF

A small, end-to-end run of this pipeline on real SEQC2 reference material:
**DNA normal**, **DNA tumor** and **RNA tumor** FASTQ, restricted to
`chr1:1,000,000-1,500,000`, with a matching chr1 FASTA and the SEQC2
high-confidence truth VCF. It is the local equivalent of the DeepVariant /
DeepSomatic case-study demos: same pipeline entry points as a production run,
but small enough to finish in minutes.

The window is the variant-dense first half of the fixed 1 Mb chr1 pilot window
(`chr1:1,000,000-2,000,000`) used by the `candidate_vcf` SEQC2 WES benchmark,
so calls from this demo line up with that work by coordinate.

The final artifact is the rescue (`final.vcf.gz`) VCF, i.e. the same
somatic-label contract consumed by the in-house model in
`candidate_vcf`.

## Data and provenance

| Role | Source | Material |
| --- | --- | --- |
| DNA normal | `SRR7890851_*.fastq.gz` (WES_LL_N_1) | HCC1395BL (normal cell line) |
| DNA tumor | `SRR7890850_*.fastq.gz` (WES_LL_T_1) | HCC1395 (tumor cell line) |
| RNA tumor | `RNA/SRR9134727_*.fastq.gz` | HCC1395 bulk poly(A) tumor RNA |
| Truth | `truth/high-confidence_s{SNV,INDEL}_in_HC_regions_v1.2.1.vcf.gz` | SEQC2 somatic truth v1.2.1 |
| Reference | GRCh38 `Homo_sapiens_assembly38.fasta` | GATK bundle |

All source files live under
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/` (see the parent
[`examples/seqc2`](../) setup) and are treated as read-only. The DNA FASTQs are
the original SRA runs of SEQC2 study `SRP162370`, archived under
`data/seqc2/DNA_FASTQ/` in the GIAB tree (with md5 manifests) and restored by
`scripts/fetch_original_fastq.sh`; if the archive is unreachable that script
downloads them from the ENA mirror and verifies the published MD5s.

The DNA FASTQs are the original SRA reads, subset by aligning them to chr1 and
keeping the pairs that overlap the interval; records keep their submitted
headers, sequences and qualities (`DNA_SOURCE=bam` falls back to extracting the
same interval reads from the consortium BAM). The RNA FASTQ is the original SRA
file, region-selected after one splice-aware hisat2 alignment of a bounded read
subset. The RNA aliquot is not the same DNA aliquot used for the WES benchmark
(documented SEQC2 caveat), so RNA absence of an ALT read is never evidence
against a DNA truth call.

## Layout

```text
chr1_demo/
├── README.md                     # this file
├── MISSING_INFORMATION.md        # known gaps + audit summary
├── .gitignore
├── config/demo.config              # Nextflow config for the demo
├── csv/
│   ├── demo_samplesheet.csv        # DNA normal / DNA tumor / RNA tumor
│   └── sample_metadata.tsv         # cell line, assay, platform, SRA run
├── reference/
│   ├── chr1.fa(.fai) + chr1.dict    # chr1-only reference
│   ├── bwa/                        # prebuilt BWA index
│   ├── star/                       # prebuilt STAR index (76 bp reads)
│   ├── genes.chr1.gtf               # chr1 annotation
│   ├── annotation/                 # dbsnp/pon/gnomad/cosmic/rediportal subsets
│   ├── intervals/chr1_1M_1.5M.bed   # demo interval
│   └── truth/                      # truth VCFs + HC regions subset
├── data/fastq/                     # 6 demo FASTQs
├── scripts/
│   ├── fetch_original_fastq.sh      # download + md5-check the SRA FASTQs
│   ├── prepare_demo_data.sh        # rebuild every asset above
│   ├── run_demo.sh                 # run the pipeline
│   ├── finalize_demo.sh            # collect final VCF + score against truth
│   ├── audit_demo.py               # asset/information completeness audit
│   └── compare_to_truth.py         # TP/FP/FN and precision/recall/F1
├── tools/deepsomatic/              # host shim for the DeepSomatic launcher
├── work/                           # Nextflow work dir (generated)
└── results/                        # Nextflow output (generated)
```

Generated assets are gitignored; `scripts/prepare_demo_data.sh` recreates
them from the read-only sources (`--force` rebuilds everything).

The reference is the complete chr1 sequence (not a cut-out), so every
coordinate is unchanged GRCh38 and the truth VCF needs no liftover. The
500 kb interval BED, not the FASTA, is what keeps the run small; the
annotation VCFs are subset to the same interval.

One host-specific shim is tracked: `tools/deepsomatic/` points DeepSomatic's
launcher at the local DeepVariant/DeepSomatic install under
`/t9k/mnt/joey/bio_utilities/deepvariant_opt` (this container has no
`/opt/deepvariant`). `config/demo.config` selects it with
`deepsomatic_bin_path`; remove that parameter on a host with the standard
`/opt/deepvariant` tree.

## Run

```bash
cd examples/seqc2/chr1_demo
bash scripts/fetch_original_fastq.sh        # only to regenerate the subset FASTQs
bash scripts/prepare_demo_data.sh           # already done in this checkout
bash scripts/run_demo.sh --dry-run          # print the Nextflow command
bash scripts/run_demo.sh                   # FASTQ -> final somatic VCF
```

The full DNA FASTQs are not kept in the demo; `fetch_original_fastq.sh`
restores them from the GIAB archive (or ENA) when the interval subset has to be
rebuilt. The cleaned demo checkout is ~3.3 GB, mostly the chr1 reference and
indexes.

The run uses the same `-with-conda` profile and shared conda cache as the
other examples. Resources are capped for the 46-CPU / ~84 GB cgroup on this
host; the whole 500 kb trio takes a fraction of a full WES run. Preparation
builds the chr1 indexes once (about 3.2 GB, a few minutes); the recorded
pipeline run took 8m 33s.

## Audit

```bash
python3 scripts/audit_demo.py --out results/final/demo_audit.txt
```

Checks every configured path, FASTQ pairing/read counts, reference
dictionary consistency, annotation indexes, truth REF alleles against the
FASTA, and the recorded results. Latest run: `OK=54, WARN=3, MISSING=0`.
The remaining gaps (model checkpoint, SNV-only truth, bounded RNA subset,
low-depth WES_LL DNA) are listed in [`MISSING_INFORMATION.md`](MISSING_INFORMATION.md).

## Outputs

The interesting final files are under `results/run/`:

- `rescue/.../*.final.vcf.gz` — final DNA+RNA somatic VCF (the demo artifact)
- `rescue/.../*.filtered.vcf.gz` — filtered rescue VCF before annotation
- `filtered/<tumor>_vs_<normal>/*.filtered.vcf.gz` — DNA and RNA consensus VCFs
- `normalized/<caller>/...` — per-caller normalized VCFs (Mutect2, Strelka2,
  DeepSomatic)
- `consensus/...`, `csv/`, `reports/`, `pipeline_info/`

`FILTER` carries the label vocabulary (`Somatic`, `Germline`, `Reference`,
`Artifact`, `NoConsensus`, `RNAedit`); `Somatic` records are the somatic calls.

## Score against truth

```bash
python3 scripts/compare_to_truth.py \
  --calls results/run/rescue/<pair>/<pair>.final.vcf.gz \
  --truth reference/truth/SEQC2_truth_somatic.chr1_1M_1.5M.vcf.gz \
  --hc-bed reference/truth/High-Confidence_Regions.chr1_1M_1.5M.bed \
  --fasta reference/chr1.fa \
  --out results/run/comparison
```

The script keeps `FILTER~Somatic` calls, normalizes both sides, restricts to
the SEQC2 high-confidence regions and reports TP/FP/FN, precision, recall and
F1 for SNVs and indels.

## Result

Recorded run on 2026-12-08 (`bash scripts/run_demo.sh`, Nextflow exit 0):
8m 33s wall time, 95 processes succeeded (10 cached from earlier attempts).
The DNA inputs are the original SRA FASTQs (`SRR7890850` tumor,
`SRR7890851` normal), md5-verified against ENA and subset to the interval.

Final artifact:

```text
results/run/rescue/SEQC2_DNA_T_vs_SEQC2_DNA_N_rescued_SEQC2_RNA_T_vs_SEQC2_DNA_N/
  SEQC2_DNA_T_vs_SEQC2_DNA_N_rescued_SEQC2_RNA_T_vs_SEQC2_DNA_N.rescue.cosmic_gnomad_annotated.final.vcf.gz
```

`scripts/finalize_demo.sh` copies it (plus a `Somatic`-only extract) to
`results/final/` and scores it against the SEQC2 truth in the high-confidence
regions:

| type | TP | FP | FN | precision | recall | F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| snv | 6 | 0 | 3 | 1.0000 | 0.6667 | 0.8000 |
| indel | 0 | 0 | 0 | n/a | n/a | n/a |
| all | 6 | 0 | 3 | 1.0000 | 0.6667 | 0.8000 |

The truth set in this window is SNV-only (9 SNVs, 0 indels), so the indel row
is undefined rather than zero. The final VCF carries 6 `Somatic` records, all
matching truth (no false positives); the three missed truth SNVs
(`chr1:1004726`, `chr1:1359218`, `chr1:1472645`) have no record in any caller
VCF for this lower-depth WES_LL pair. RNA support is visible on
`chr1:1049980`, which is called by all six DNA/RNA caller roles. The DNA-only
consensus scores the same 6/9 SNVs on this window, so the demo's value is the
complete FASTQ-to-final path rather than a benchmark gain.

Saved evidence: `results/final/comparison_final/comparison.{json,md}`,
`results/final/comparison_dna/comparison.{json,md}` and
`results/run/pipeline_info/execution_trace_*.txt`.

## Relation to candidate_vcf

This demo stops at the pipeline's final somatic VCF, which is the label
contract consumed by the in-house model in `candidate_vcf`. Running the model
itself needs its checkpoint and inference bundle; the checkpoint referenced by
the recorded SEQC2 WES pilot
(`.../EvoSomatic_Pileup/results/formal_3sample_alignment_genome_evo_candidate_stats_pileup_a100/phase3_v3/phase3_v3_best.pt`)
is not present in this environment, so the demo does not claim a
model-inference result. The `classifier.pt` files found under
`candidate_vcf/.artifacts` are 70 KB test fixtures, not trained weights.
