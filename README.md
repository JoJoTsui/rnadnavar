<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-rnadnavar_logo_dark.png">
    <img alt="nf-core/rnadnavar" src="docs/images/nf-core-rnadnavar_logo_light.png">
  </picture>
</h1>

# :warning: UNDER ACTIVE DEVELOPMENT :warning:

> [!NOTE]
> This repository is a heavily modified fork of [nf-core/rnadnavar](https://github.com/nf-core/rnadnavar), developed as **EnsembleVar**. Full attribution for the original pipeline remains with the nf-core/rnadnavar authors (see [Credits](#credits)).

[![GitHub Actions CI Status](https://github.com/nf-core/rnadnavar/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/rnadnavar/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/rnadnavar/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/rnadnavar/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/rnadnavar/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A524.10.5-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.3.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.3.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/rnadnavar)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23rnadnavar-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/rnadnavar)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

The **nf-core/rnadnavar** is a bioinformatics best-practice
analysis pipeline for RNA somatic mutation detection
able to perform in parallel.

Initially designed for cancer research, the pipeline
uses different variant calling algorithms and applies a
consensus approach. A final filtering stage, should
provide a set of annotated somatic variants.

The pipeline is built using [Nextflow](https://www.nextflow.io), a workflow tool to run tasks across
multiple compute infrastructures in a very portable
manner. It uses Docker/Singularity containers making
installation trivial and results highly reproducible.
The [Nextflow DSL2](https://www.nextflow.io/docs/latest/dsl2.html) implementation of this
pipeline uses one container per process which makes it
much easier to maintain and update software
dependencies. Where possible, these processes have been
submitted to and installed from [nf-core/modules](https://github.com/nf-core/modules) in order to make them available to all nf-core pipelines, and to everyone within the Nextflow community!

<!-- TODO nf-core:
  Complete this sentence with a 2-3 sentence summary of what types of data the pipeline ingests, a brief overview of the
  major pipeline sections and the types of output it produces. You're giving an overview to someone new
  to nf-core here, in 15-20 seconds. For an example, see https://github.com/nf-core/rnaseq/blob/master/README.md#introduction
-->

## Pipeline summary

Depending on the options and samples provided, the
pipeline will run different tasks. This is controlled
mainly through `--step` and `--tools` parameters. This
is a summary of the possible tasks to run with the pipeline:

- Quality control and trimming (enabled by
  `--trim_fastq` and runs [`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and
  [`fastp`](https://github.com/OpenGene/fastp))
- Map Reads to Reference (BWA-mem, BWA-mem2, dragmap
  and/or STAR)
- GATK preprocessing for DNA and RNA bulk sequencing
  samples (`GATK MarkDuplicates`, `GATK SplitNCigarReads`,`GATK
BaseRecalibrator` and `GATK ApplyBQSR`)
- Summarise alignment statistics (`samtools stats`, `mosdepth`)
- Variant calling (enabled with `--tools`)
  - `Mutect2`
  - `Strelka2`
  - `DeepSomatic`

  SAGE and Manta modules are present in the repository but are currently unused by the active workflow.

> [!NOTE]
> **Panel of Normals (PON):** By default, Mutect2 uses the GATK-provided Panel of Normals if no custom PON is specified via `--pon`. For production analyses, consider providing a study-specific PON matched to your sample population for improved variant calling specificity. See the [GATK documentation](https://gatk.broadinstitute.org/hc/en-us/articles/360035890631-Panel-of-Normals-PON-) for details on creating a custom PON.

- Annotation with `VEP` (enabled with `--tools` adding
  `vep`)
- Normalisation of VCFs with VT (enabled with `--tools`
  adding `normalisation`)
- Transformation of VCF to MAF and consensus of variant
  calling results (enabled with `--tools` adding
  `consensus`)
- Filtering of MAF files applying optional gnomad,
  whitelisting and blacklisting (enabled with `--tools`
  adding `filtering`)
- RNA editing annotation of rescue variants with REDIportal
  database to distinguish true somatic mutations from RNA
  editing events (enabled with `--enable_rna_annotation`)
- Realignment step where reads from regions where a variant
  was found will be extracted and re-processed, only for
  RNA due to higher levels of background noise (enabled
  with `--tools` adding `realignment`).
- Filtering of MAF files specific for RNA (enabled with
  `--tools` adding `rna_filtering`)

<p align="center">
    <img title="RNADNAVAR Workflow"
src="docs/images/rnadnavar_schemav3.png">
</p>

## Training dataset and labels

Start with the [EvoSomatic input guide](docs/EVOSOMATIC_FORMAL_INPUTS.md).
`model-inputs-v5` contains 112 indexed GRCh38 VCFs with Germline and
Somatic labels. Candidate generation and Reference labels come later.

- For DNA-only development, use the [CASTLE folds](docs/EVOSOMATIC_FORMAL_INPUTS.md#castle).
- For a paired comparison, combine CASTLE with the
  [shared Seq2Neo v3 labels](docs/EVOSOMATIC_SEQ2NEO_V3.md#which-manifest-to-use)
  in **both** arms. Keep the same 29 development donors and reserve the
  seven report-only donors. Use the RNA-assisted set only for a separate
  sensitivity analysis.

The [DNA-only baseline](docs/EVOSOMATIC_FORMAL_INPUTS.md#seq2neo) is
acceptable for paired evaluation. The effect of RNA remains unmeasured.
Formal Seq2Neo training and calibration remain on hold.

### Historical releases

[Model inputs v4](docs/EVOSOMATIC_MODEL_INPUTS_V4.md) covers the smaller
R16 experiment and mixed pilot.

The QC-gated supplementary release lives under
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_unified_candidates_20261207/`.
See `dataset_v4/README.md` for the layout and `SUPPLEMENT_QC.md` for the
evidence. The **main** callset is the final labelled rescue VCF and the **supplementary**
callset comes from the DNA intermediate caller VCFs (mutect2 / deepsomatic /
strelka) with credibility gates (caller depth, zero-coverage Germline removal,
fragment support).

| Subset | Samples | Unified records |
|---|---:|---:|
| 6 | 6 | 1,048,692 |
| 12 | 12 | 5,316,468 |
| 44 | 44 | 12,285,166 |
| 51 (unique individuals) | 51 | 14,157,363 |
| 63 | 63 | 15,802,177 |

- Sample subsets: [`records/2026-12-08-evosomatic-dataset-subsets/README.md`](records/2026-12-08-evosomatic-dataset-subsets/README.md)
- [Audit v4 supplementary hard negatives](docs/V4_HARD_NEGATIVES.md) before considering a separate binary training supplement.
- Obsolete dataset/labelling documentation: [`docs/obsolete/INDEX.md`](docs/obsolete/INDEX.md)

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data.

<!-- TODO nf-core: Describe the minimum required steps to execute the pipeline, e.g. how to prepare samplesheets.
    Explain what rows and columns represent. For instance (please edit as appropriate):

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:


```csv
sample,lane,fastq_1,fastq_2
CONTROL_REP1,LX,AEG588A1_S1_L002_R1_001.fastq.gz,
AEG588A1_S1_L002_R2_001.fastq.gz
```

Each row represents a fastq file (single-end) or a pair of fastq files (paired end).

-->

Now, you can run the pipeline using:

<!-- TODO nf-core: update the following command to include all required parameters for a minimal example -->

```bash
nextflow run nf-core/rnadnavar \
  -profile <docker/singularity/.../institute> \
  --input samplesheet.csv \
  --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

For more details and further functionality, please refer to the [usage documentation](https://nf-co.re/rnadnavar/usage) and the [parameter documentation](https://nf-co.re/rnadnavar/parameters).

## Cohort (seq2neo)

The **seq2neo** cohort is the reference dataset used to develop and evaluate EnsembleVar. It comprises **66 eligible patients** drawn from three SRA projects — PRJNA298376 (67 patients in the manifest), PRJNA298330 (8) and PRJNA298310 (1) — with 10 further patients excluded as incomplete (missing one or more modalities). Each patient contributes three modalities: **DN** (DNA normal, status 0), **DT** (DNA tumor, status 1) and **RT** (RNA tumor, status 2). All data are Illumina WES (DNA) and RNA-seq (RNA), processed against GRCh38 (GATK bundle) with WES intervals (`ukb.pad50.broad.pad50.union.bed`, `wes = true`). In total the cohort spans 580 FASTQ files, ~56.2 billion reads / 8.08 Tbases.

For cross-validation, the patients are partitioned into four **disease-exclusive folds** (each disease appears in exactly one set):

| Set  | Patients | Disease(s)                                                              |
| ---- | -------- | ----------------------------------------------------------------------- |
| set1 | 15       | Colorectal                                                              |
| set2 | 20       | Colon                                                                   |
| set3 | 16       | Ampullary / Bile duct / Cholangiocarcinoma / Esophageal / Melanoma      |
| set4 | 15       | Gastric / Lung / Pancreatic / Rectal                                    |

## Running the seq2neo cohort

Cohort execution is driven by wrapper scripts in [`examples/seq2neo/`](examples/seq2neo/):

1. **Parse** — `parse.sh` parses the raw SRA manifests into a merged sample database (`merged.json`) and per-fold membership lists.
2. **Run** — `run_set1.sh` … `run_set4.sh` (per fold) or `run_single.sh` (one patient). For each patient a three-row samplesheet (DN/DT/RT) is generated and the pipeline is invoked per sample from raw FASTQ (`step = mapping`) with `tools = deepsomatic,mutect2,strelka,vep,norm,consensus,rescue,filtering,rna_filtering,realignment`, `realignment_mode = vcf`, `trim_fastq = true`, and REDIportal RNA-editing plus COSMIC/gnomAD annotation enabled (see `examples/seq2neo/seq2neo.shared.config`). Completion of a sample is gated on the existence of a rescue VCF.
3. **Statistics** — downstream statistics are produced by `run_stats.sh`, which drives `python -m vcf_stats.seq2neo.cli`.

See [`examples/seq2neo/README.usage.md`](examples/seq2neo/README.usage.md) for full operator details (configuration, dry-run, resume, output layout).

## Pipeline output

To see the results of an example test run with a full size dataset refer to the [results](https://nf-co.re/rnadnavar/results) tab on the nf-core website pipeline page.
For more details about the output files and reports, please refer to the
[output documentation](https://nf-co.re/rnadnavar/output).

## Credits

The nf-core/rnadnavar was originally written by Raquel
Manzano Garcia at Cancer Research UK Cambridge Institute
with the continuous support of [Maxime U Garcia](https://github.com/maxulysse). The
workflow is based on
[RNA-MuTect](https://github.com/broadinstitute/RNA_MUTECT_1.0-1) which was
originally published by [Yizhak, _et al_ 2019 (Science)](https://www.science.org/doi/10.1126/science.aaw0726)

We thank the following people for their assistance in the development of this pipeline:
TBC

<!-- TODO nf-core: If applicable, make list of people who have also contributed -->

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#rnadnavar` channel](https://nfcore.slack.com/channels/rnadnavar) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use nf-core/rnadnavar for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
