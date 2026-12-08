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

Current documents for the training dataset and the main + supplementary labelling
methods are listed in the [obsolete archive index](obsolete/INDEX.md#current-authoritative-documents).
Obsolete dataset/labelling documents are archived under [`obsolete/`](obsolete/INDEX.md)
with the reason and the replacement for each; they are kept only for back-tracing.

You can find a lot more documentation about installing, configuring and running nf-core pipelines on the website: [https://nf-co.re](https://nf-co.re)
