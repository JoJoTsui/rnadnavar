# nf-core/rnadnavar: Documentation

The nf-core/rnadnavar documentation is split into the following pages:

- [Usage](usage.md)
  - An overview of how the pipeline works, how to run it and a description of all of the different command-line flags.
- [Output](output.md)
  - An overview of the different results produced by the pipeline and how to interpret them.
- [Dataset Inventory](DATASET_INVENTORY.md)
  - What data is available (cohorts, modalities, FASTQ/BAM/VCF, truth sets, sizes, readiness), including benchmark datasets and the in-progress EGAD00001011302 download.
- [Cohort 63 ensemble methods](METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md)
  - End-to-end methods reference for the approved 63-sample `separated_three_class_v2` release: inputs, consensus and rescue rules, three-class labeling, QC, release paths, validation, and limitations.
- [Consensus Logic Explained](consensus_logic_explained.md)
  - Detailed explanation of the within-modality consensus calling algorithm.
- [Rescue Workflow](rescue_workflow.md)
  - Comprehensive guide to the cross-modality rescue workflow for DNA-RNA variant validation.
- [VCF Realignment Comprehensive Guide](VCF_REALIGNMENT.md)
  - Complete guide to the VCF-based RNA realignment workflow, including architecture, configuration, and troubleshooting.
- [RNA Editing Annotation Guide](RNA_EDITING_ANNOTATION_GUIDE.md)
  - Complete guide to RNA editing annotation functionality, including setup, configuration, and troubleshooting.
- [RNA Editing Logging Guide](RNA_EDITING_LOGGING_GUIDE.md)
  - Detailed information about logging and monitoring for RNA editing annotation processes.
- [MAF Filtering Comprehensive Guide](MAF_FILTERING_COMPREHENSIVE_GUIDE.md)
  - Comprehensive guide to MAF filtering functionality and configuration options.

## Dataset and labelling documentation

Start with the [EvoSomatic input guide](EVOSOMATIC_FORMAL_INPUTS.md) for
the CASTLE and Seq2Neo VCF inventory, splits, checksums and limits on use.
Follow the [release checks](EVOSOMATIC_FORMAL_INPUTS.md#verify-the-seq2neo-releases)
before using the manifests.

For paired development, use [shared Seq2Neo v3](EVOSOMATIC_SEQ2NEO_V3.md)
with CASTLE. Compare the DNA-only and DNA–RNA arms on the same labels.
The [v2 report](EVOSOMATIC_SEQ2NEO_MIXED_HQ.md) documents the stricter
control and the original false-positive audit.

### Earlier experiments and source records

- [Model inputs v4](EVOSOMATIC_MODEL_INPUTS_V4.md) covers the R16 DNA cohort, the mixed pilot, STAR RNA handling and candidate generation.
- [Dataset status on 21 December](EVOSOMATIC_DATASET_STATUS.md) records the restored inputs and backup.
- [Seq2Neo label refinement on 21 December](EVOSOMATIC_SEQ2NEO_LABEL_REFINEMENT.md) describes the primary v5 labels and the early mixed design.
- [CASTLE settings on 19 December](EVOSOMATIC_CASTLE_DATASET_SETTINGS.md) describes the historical candidate and demo rosters.
- [Training data decision on 15 December](EVOSOMATIC_TRAINING_DATA_20261215.md) records the public inputs and CASTLE read recovery.
- The [archive index](obsolete/INDEX.md) lists superseded methods and their replacements.

You can find a lot more documentation about installing, configuring and running nf-core pipelines on the website: [https://nf-co.re](https://nf-co.re)
