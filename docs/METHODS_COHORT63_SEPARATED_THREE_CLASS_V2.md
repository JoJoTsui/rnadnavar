# Cohort 63 ensemble methods: `separated_three_class_v2`

**Status:** methods reference for the approved weak-label release
`seq2neo_separated_three_class_v2_cohort63_20260921` (approved 2026-09-21).
It documents the exact computational rules that produced the 63-sample labels.
It is not an independent biological-truth certification and it does not change
the immutable `TRAINING_ELIGIBLE=NO` flags stored inside the VCFs.

**Audience:** manuscript methods authors, pipeline maintainers, and agents
answering questions about the cohort63 release or reproducing it.

**Related documents.** This is the single end-to-end methods reference. The
policy rationale is in `docs/obsolete/dataset_labelling/SEPARATED_THREE_CLASS_V2.md`; the cohort runbook is
in `docs/obsolete/dataset_labelling/THREE_CLASS_COHORT_RERUN.md`; the validation evidence is in
`docs/validation/separated_three_class_v2_20260919/` and
`docs/validation/three_class_cohort_20260921/`; the model-loading guide is
`examples/seq2neo/docs/TRAINING_DATA_GUIDE.md`.

---

## 0. TL;DR

The release was produced by a three-stage ensemble over existing caller VCFs:

```text
3 DNA caller VCFs ──► within-modality DNA consensus  (seqc2_refined_v2)
                              │
                              ├──► existing annotated realignment rescue
                              │         │
                              │         ▼
                              │    gated realignment rescue  (seqc2_refined_gate_v1)
                              │         │
                              ▼         ▼
                    separated three-class union  (separated_three_class_v2)
                              ▲
3 DNA caller VCFs ──► native negative nominations  (native_three_class_v1)
                              │
                              ▼
                    final labels: Somatic / Germline / Reference / NoConsensus
```

* **Release:** 63 samples, 14,342,597 variant records — Somatic 28,241,
  Germline 1,522,528, Reference 12,791,828.
* **Canonical output root:**
  `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919`
* **Canonical training table:**
  `handoff_review_20260921/cohort63.review.parquet`
* **Canonical VCFs:**
  `<SAMPLE>/attempt001/three_class.rescue.vcf.gz` (final labels) and
  `<SAMPLE>/attempt001/three_class.consensus.vcf.gz` (DNA intermediate).
* **Approval sidecar:**
  `cohort63_handoff_tools_20260921/RELEASE_APPROVAL.json`.
* The label release used existing caller/realignment outputs read-only:
  no mapping, variant calling, RNA realignment, or fresh VEP was run.

---

## 1. Version identity and scope

### 1.1 Version identity

| Item | Value |
|---|---|
| Release ID | `seq2neo_separated_three_class_v2_cohort63_20260921` |
| Label policy | `separated_three_class_v2` |
| DNA consensus policy | `seqc2_refined_v2` |
| Rescue gate policy | `seqc2_refined_gate_v1` |
| Native negative policy | `native_three_class_v1` |
| Approval date | 2026-09-21 |
| Approval scope | 58 train-pool samples; 5 reserved samples held out |
| Release status | `approved_workflow_derived_weak_label_release` |
| Training flag in VCFs | `TRAINING_ELIGIBLE=NO` (immutable pre-approval snapshot) |
| Cohort runner config | `examples/seq2neo/config/separated_three_class_v2_cohort.json` |
| Cohort wrapper | `examples/seq2neo/run_three_class_cohort.sh` |
| Cohort driver | `examples/seq2neo/scripts/run_refined_cohort.py` |

The approval sidecar is authoritative for the scoped release. The
`TRAINING_ELIGIBLE=NO` value inside each VCF is retained deliberately: a
consumer must explicitly acknowledge the hash-bound sidecar rather than
globally treating every `TRAINING_ELIGIBLE=NO` record as approved or every
unflagged record as safe.

### 1.2 What this method changes relative to earlier releases

The preceding cohort release used `seqc2_refined_v2+seqc2_refined_gate_v1`
without a separated negative-class layer (output root
`output_refined_native_v2_20260916`). The earlier `three_class_v1` experiment
is retained as a counterexample: it reused inherited rescue labels and
population-AF annotations as new vetoes against the Somatic baseline and lost
Somatic benchmark true positives. `separated_three_class_v2` instead:

1. preserves the established Somatic allele set exactly at each stage;
2. derives Germline/Reference candidates only from explicit DeepSomatic native
   `GERMLINE`/`RefCall` output plus paired read corroboration; and
3. emits `NoConsensus` for everything else, without converting uncertain
   records to Reference.

The methods below describe the policy as it was frozen for the 2026-09-19
validation and used for the 2026-09-19 → 2026-09-21 cohort run.

### 1.3 What this document is not

This document is not a claim of:

* independent Germline/Reference genotype truth;
* complete label QC (the 299-read negative-evidence gate was **not** applied as
  a release requirement);
* whole-cohort BAM identity or integrity certification;
* fresh VEP/CSQ annotation (available annotations were inherited);
* approval of the original 66-sample candidate inventory. The release is the
  reviewed 63-sample subset only.

---

## 2. Cohort and inputs

### 2.1 Cohort

| Attribute | Value |
|---|---|
| Source cohorts | PRJNA298310 (melanoma), PRJNA298330, PRJNA298376 |
| Manifest rows | 66 `project_patient` combinations |
| Distinct patients | 59 |
| Released samples | 63 |
| Excluded samples | `PRJNA298330_4032`, `PRJNA298376_4081`, `PRJNA298376_4255` |
| Modalities | DN (normal DNA WES), DT (tumour DNA WES), RT (tumour RNA-seq) |
| Genome build | GRCh38 (`Homo_sapiens_assembly38`) |
| Diseases (63) | colon 19, colorectal 13, cholangiocarcinoma 9, pancreatic 6, rectal 6, esophageal 3, bile duct 2, lung 2, ampullary 1, gastric 1, melanoma 1 |
| Train-pool / reserved | 58 / 5 |
| Reserved samples | `PRJNA298310_3812`, `PRJNA298376_4166`, `PRJNA298376_4214`, `PRJNA298376_4231`, `PRJNA298376_4242` |

The three excluded samples completed the v2 candidate run but were not
re-admitted to the release. Their historical anomaly evidence is recorded in
`docs/obsolete/dataset_labelling/RERUN_LABEL_ANOMALY_ANALYSIS.md` and
`docs/validation/three_class_cohort_20260921/SAMPLE_EXCLUSIONS.md`.

### 2.2 Upstream processing (committed cohort configuration)

The label release consumes the output of the main pipeline. The committed
cohort configuration is `examples/seq2neo/seq2neo.shared.config`; the key
values are:

| Step | Configuration |
|---|---|
| DNA alignment | BWA-MEM (`aligner = "bwa-mem"`) |
| RNA alignment | STAR |
| Realignment | HISAT2-based VCF realignment (`realignment_mode = "vcf"`) |
| Preprocessing | GATK MarkDuplicates, BQSR (DNA), SplitNCigarReads (RNA) |
| Somatic callers | Mutect2, Strelka2, DeepSomatic |
| Annotation | Ensembl VEP 115, REDIportal v3, COSMIC v103, gnomAD exomes |
| Capture intervals | `ukb.pad50.broad.pad50.union.bed` |
| Other params | `wes = true`, `trim_fastq = true`, `save_bam_mapped = true` |

The source run records its software versions in
`pipeline_info/nf_core_rnadnavar_software_mqc_versions.yml`. One inspected
source run (`PRJNA298310_3812`, execution report dated 2026-04-10) reports:

| Tool | Version |
|---|---|
| Nextflow / pipeline | 25.10.4 / nf-core/rnadnavar `v1.0dev` |
| BWA | 0.7.18-r1243 |
| STAR | 2.7.11b |
| HISAT2 | 2.2.1 |
| GATK (incl. Mutect2) | 4.6.1.0 |
| Strelka2 | 2.9.10 |
| DeepSomatic | 1.9.0 |
| bcftools | 1.22 (normalization), 1.21 (other steps) |
| samtools | 1.21 |
| Ensembl VEP | 115.2 |
| vt | 2015.11.10 |
| fastp / FastQC | 0.24.0 / 0.12.1 |
| Picard / mosdepth | 3.3.0 / 0.3.10 |
| Python (upstream consensus/rescue) | 3.8.20 (cyvcf2 0.31.1) |
| Python (annotation) | 3.12.13 (pysam 0.22.1) |

These are source-run values, not a per-sample certification. For a manuscript,
confirm the versions from the per-sample `pipeline_info` of the exact caller
VCFs used; the cohort label rerun itself only records the code hashes and the
commands in each `completion.json`.

The label rerun executed with the repository `.venv`
(`/t9k/mnt/hdd/work/Vax/pipeline/rnadnavar/.venv/bin/python`; Python 3.10.12,
pysam 0.24.0 in the inspected checkout) and `bcftools` from `PATH` (1.21 in the
inspected checkout).

### 2.3 Ensemble inputs per sample

| Input | Count | Notes |
|---|---:|---|
| DNA caller VCFs | 3 | Mutect2, Strelka2, DeepSomatic; tumour-normal |
| RNA realignment caller VCFs | 3 | Same callers on HISAT2-realigned RNA |
| Annotated realignment rescue VCF | 1 | Existing second-rescue output, sampleless, 8-column, already filtered/stripped |
| BAMs | 3 | DN, DT, RT; used for the BAM evidence sidecar, not for label generation |

The candidate manifest is
`examples/seq2neo/data/processed/sample_manifest.tsv` (66 rows). Each row
provides the six caller VCFs, the annotated rescue VCF, and the three BAM
paths. The release manifest is
`handoff_review_20260921/cohort63.review.tsv` (63 rows).

A companion BAM-derived evidence sidecar was generated after the release at
`examples/seq2neo/info_v1_20260922/`. It recomputes DN/DT/RT read evidence for
the same 14,342,597 alleles from the registered BAMs, retains the approved
`FILTER`, and keys every row by `sample_id,CHROM,POS,REF,ALT`. It is a
model-feature input, not a relabeling; see
`examples/seq2neo/docs/COHORT63_INFO_INTEGRATION.md`.

Source files are read-only. The cohort driver refuses outputs or work
directories that overlap a source root.

---

## 3. Normalization and allele identity

All consensus and rescue operations use an exact allele key:

```text
(CHROM, POS, REF, ALT)
```

`ALT` is the comma-joined ALT field for multiallelic records; keys are never
matched by position alone.

For the three DNA caller VCFs, the cohort driver makes private normalized
copies:

```bash
bcftools norm -f <GRCh38.fasta> -c e -d exact <caller>.vcf.gz -Oz -o sample.<caller>.vcf.gz
bcftools index -t sample.<caller>.vcf.gz
```

`-c e` exits on a REF mismatch; `-d exact` removes exact duplicate records.
The upstream caller VCFs carry a `bcftools norm --multiallelics -any`
provenance header (verified for the inspected DeepSomatic VCF); the cohort
rerun adds left-alignment and REF checking without rewriting the source.
RNA caller VCFs and the annotated rescue VCF are used as supplied (the rescue
VCF must be sampleless and must not already carry `GATE_POLICY`).

### 3.1 Eligible support votes

A caller record contributes to consensus support only when:

* the caller's own normalized class is not `Artifact`;
* the record is not multiallelic and does not carry more than one ALT index;
* tumor allele-specific `AD` exists and the tumor ALT count is
  `>= 3` (`consensus_min_alt_support`).

Missing or invalid `AD` cannot vote. A measured zero is a real zero, not a
missing value. A caller with `PASS` but only 1–2 ALT reads is not a support
vote. In this cohort the floor is 3 for every record; a record without tumor
AD evidence is not a support vote.

### 3.2 Caller-level biological normalization

| Caller | Somatic | Germline | Reference | Everything else |
|---|---|---|---|---|
| DeepSomatic | `PASS` or `.` | `GERMLINE` | `RefCall` | `Artifact` |
| Mutect2 | `PASS` or `.` | germline/haplotype filters | panel-of-normals, contamination, possible-NUMT | `Artifact` |
| Strelka2 | `PASS` or `.` | NT het/hom with sufficient normal depth | NT ref with sufficient normal depth | `Artifact` |

This normalization is used by the threshold classifier and for descriptive
`FILTERS_NORMALIZED`. The refined SNV policy does **not** use majority voting
over these labels; it uses the native DeepSomatic/Mutect2 evidence described
below.

---

## 4. Stage 1 — DNA consensus (`seqc2_refined_v2`)

Entry point:

```bash
python bin/run_consensus_vcf.py \
  --input_dir <normalized_dna_inputs> \
  --expected_callers deepsomatic,mutect2,strelka \
  --experimental-refined-native \
  --out_prefix <attempt>/refined
```

The output is an 8-column, sampleless VCF. `FILTER` is the unified biological
class; `CLASSIFICATION_RATIONALE` records the policy branch and the caller-native
measurements.

### 4.1 SNV admission

For each biallelic SNV:

1. **DeepSomatic native pass.** If the DeepSomatic native `FILTER` is `PASS`
   or `.`, admit as Somatic (`branch:snv_native_pass`).
2. **Soft-corroborated DeepSomatic.** Otherwise, admit as Somatic only when:
   * DeepSomatic `QUAL > 0`;
   * the Mutect2 `FILTER` is a subset of
     `{PASS, ., contamination, weak_evidence}`;
   * Mutect2 `TLOD >= 12`; and
   * Mutect2 `GERMQ >= 60`.
3. **No majority fallback.** Any other SNV is `NoConsensus`, even if two
   callers otherwise agree. A locus with no DeepSomatic record is not admitted
   by this rule.

The rule is deliberately SNV-only. It preserves the established SEQC2-derived
DNA Somatic baseline and avoids promoting a normalized non-PASS record merely
because its label maps to `Somatic`.

### 4.2 Indel admission

An indel is first tested against the refined native branch. For a biallelic
sequence indel (`len(REF) != len(ALT)`, alphabet `ACGTN`), all of the following
are required:

* DeepSomatic tumor `AD` ALT `>= 3`;
* Mutect2 tumor `AD` ALT `>= 2` (or `>= 3` for the reciprocal branch);
* Mutect2 normal `DP >= 10` and normal `AD` ALT `= 0`;
* Mutect2 `GERMQ >= 20` and `TLOD > 0`;
* DeepSomatic `QUAL` available.

Admission branches:

| Branch | Additional requirement |
|---|---|
| `indel_high_confidence` | DeepSomatic `PASS`/`.`; Mutect2 soft filter; Mutect2 ALT `>= 2`; DeepSomatic `QUAL >= 20` |
| `indel_moderate_strand` | Same as above, but DeepSomatic `QUAL >= 10` and Mutect2 `SB` has `>= 1` ALT read on each strand |
| `indel_reciprocal_single_event` | Mutect2 `PASS`/`.`; Mutect2 ALT `>= 3`; `ECNT = 1`; DeepSomatic `PASS`/`.`/`RefCall`; DeepSomatic `QUAL > 0` |

If no refined branch applies, indels fall back to the **ordinary threshold
classifier**: at least two eligible caller votes for the indel, majority
biological class, and a tie resolves to `Artifact`. This fallback is why the
policy preserves the established indel behavior rather than forcing all
indels through the SNV rule.

### 4.3 Vetoes

A refined Somatic admission is blocked when:

* `GNOMAD_AF > 0.001` (case-insensitive lookup; malformed available AF fails
  closed); or
* `DNA_VERIFICATION` is `rejected` or `inconclusive`.

In the cohort's DNA consensus inputs these annotation fields are generally
absent; the vetoes matter when inherited annotations are present, especially
at the rescue stage. A blocked SNV becomes `NoConsensus`. For an indel, the
veto blocks only the refined branch; the record can still be classified by the
ordinary threshold fallback, exactly as the established policy did.

### 4.4 Output and provenance

For every record:

* `FILTER` = `Somatic`, `Germline`, `Reference`, `Artifact`, or `NoConsensus`;
* `CLASSIFICATION_RATIONALE` starts with `rule:seqc2_refined_v2`, records the
  branch, and includes caller-native measurements;
* `ENS_SUPPORT` is descriptive `k/n` (supporting callers / expected panel),
  not a calibrated probability;
* original caller filters remain in `FILTERS_ORIGINAL`,
  `FILTERS_NORMALIZED`, and `FILTERS_CATEGORY`.

The DNA consensus output used by the release is `refined.vcf.gz`. It is
published as `three_class.consensus.vcf.gz` after the three-class union; the
release's training table is built from the final rescue, not from the DNA
consensus.

---

## 5. Stage 2 — realignment rescue gate (`seqc2_refined_gate_v1`)

### 5.1 Upstream rescue context

The annotated rescue input is the pipeline's **second rescue**, produced after
RNA reads were realigned to candidate regions with HISAT2 and recalled with
Mutect2, Strelka2, and DeepSomatic. The upstream cross-modality rescue
classifier assigns a biological label by comparing the DNA and RNA consensus
labels; when neither modality has a consensus label, individual DNA and RNA
callers can promote a Somatic site (at least one DNA caller and at least two
RNA callers agreeing on Somatic). A DNA `Artifact` label vetoes an RNA-driven
override by default. The upstream output is then annotated (REDIportal,
COSMIC, gnomAD, and VEP where available) and filtered/stripped; the
2026-09-16 cohort preflight recorded no VEP CSQ in the 66 rescue VCFs.

The cohort release does **not** recompute that classifier. It applies a
conservative gate to the existing annotated rescue labels. This is why the
release can be reproduced from existing VCFs without RNA realignment or
calling. The cohort's DNA consensus is recomputed from the caller VCFs for the
gate; the annotated rescue remains the existing upstream product.

### 5.2 Gate inputs and eligibility

Entry point:

```bash
python bin/apply_refined_rescue.py \
  --dna-consensus <attempt>/refined.vcf.gz \
  --annotated-rescue <original_rescue.vcf.gz> \
  --alignment-round realignment \
  --dna-vcf deepsomatic=<...> --dna-vcf mutect2=<...> --dna-vcf strelka=<...> \
  --rna-vcf deepsomatic=<...> --rna-vcf mutect2=<...> --rna-vcf strelka=<...> \
  --outdir <work>/rescue
```

Eligibility is computed from the caller VCFs, not from file names or mere
`PASS` presence:

| Evidence | Rule |
|---|---|
| DNA nominator | Caller in `{deepsomatic, mutect2, strelka}`; tumor ALT count `> 0`; for DeepSomatic, native `FILTER` must be `PASS` or `.` |
| RNA eligible caller | Caller in the same panel; native `FILTER` in `{PASS, ., Somatic}`; tumor ALT count `>= 3` |
| Distinctness | RNA support counts distinct caller identities; first-round and realignment votes are never summed |

### 5.3 Decision table

For each allele in the union of the DNA consensus and the annotated rescue:

| DNA label | Rescue label | Gate result |
|---|---|---|
| `Somatic` | any | `Somatic` — DNA baseline retained (`retained_dna_baseline`) |
| not `Somatic` | any non-`Somatic` | that rescue negative label — retained (`retained_rescue_negative`) |
| `Artifact`/`Germline`/`Reference`/`RNAedit` | absent or `Somatic` | the DNA negative label — protected (`protected_dna_negative`) |
| `NoConsensus`/absent | `Somatic` | `Somatic` only if the gate passes (`dna_nominated_rna_supported`), else `NoConsensus` |
| `NoConsensus`/absent | absent | `NoConsensus` |

The gate passes only when **all** of the following hold:

1. the allele is a biallelic SNP (`len(REF) == len(ALT) == 1`, alphabet
   `ACGT`);
2. the rescue label is `Somatic` (`PASS`/`.` are also accepted by the primitive,
   but the annotated rescue uses biological labels);
3. at least one DNA caller nominates the allele;
4. at least two distinct RNA callers are eligible;
5. no biological veto: `GNOMAD_AF <= 0.001` (malformed available AF fails
   closed), and no canonical REDIportal editing event with
   `N_DNA_CALLERS_SOMATIC == 0`;
6. `DNA_VERIFICATION` is not `rejected` or `inconclusive`.

Only Somatic additions are possible. The gate never promotes Germline,
Reference, Artifact, or RNAedit records.

### 5.4 Output and provenance

The output is `refined.rescue.vcf.gz`, later published as
`three_class.rescue.vcf.gz`. It carries:

* `GATE_POLICY=seqc2_refined_gate_v1`;
* `GATE_ALIGNMENT_ROUND=realignment`;
* `GATE_DNA_NOMINATORS`, `GATE_RNA_ELIGIBLE`;
* percent-encoded `GATE_SOURCE_RECORD` and `GATE_DNA_RECORD`;
* `UNIFIED_FILTER`, `UNIFIED_FILTER_DNA`;
* `PASSES_CONSENSUS_DNA`, `RESCUED`, `RESCUE_PROMOTED`;
* `CLASSIFICATION_RATIONALE` with the decision branch.

A retained Somatic DNA baseline whose chosen source record carries an
annotation conflict is counted as `baseline_annotation_conflicts`; it is not
silently relabeled.

---

## 6. Stage 3 — separated three-class labeling (`separated_three_class_v2`)

The three-class layer runs **twice**: once against the DNA consensus
(`--stage consensus`) and once against the final rescue (`--stage
realignment`). Each run produces an independent candidate VCF. The release's
training table uses the final rescue output.

### 6.1 Native negative nominations (`native_three_class_v1`)

A separate consensus invocation is run on the same normalized DNA inputs with
both experimental flags:

```bash
python bin/run_consensus_vcf.py \
  --input_dir <normalized_dna_inputs> \
  --expected_callers deepsomatic,mutect2,strelka \
  --experimental-refined-native \
  --experimental-three-class \
  --out_prefix <attempt>/native
```

This VCF is a **nomination source**, not a second Somatic baseline. Its
Somatic labels are not used by the union.

A native negative nomination requires all of:

* biallelic `ACGT` allele, no multiallelic record;
* explicit DeepSomatic native `FILTER` of `GERMLINE` (→ Germline) or `RefCall`
  (→ Reference) — never a failed Somatic call;
* DeepSomatic tumor `GQ >= 30`;
* valid tumor `AD`/`DP`; `DP >= 20` and `sum(AD) >= 20`;
* if `PL` is supplied, a 3-value vector consistent with the target class
  ordering (Germline: `PL[1]` strictly smallest; Reference: `PL[0]` strictly
  smallest);
* Germline: tumor ALT `>= 3`;
* Reference: tumor ALT `<= 2` and ALT fraction `<= 0.05`.

`GQ` is a DeepSomatic model-confidence value, not a normal-sample genotype
confidence. DeepSomatic `GERMLINE` records may carry `GT=0/0`; GT is not
reinterpreted as Reference.

### 6.2 Corroboration and conflicts

Mutect2 and Strelka2 read evidence can corroborate or contradict a native
nomination, but cannot nominate a negative class by merely failing Somatic
admission:

| Candidate | Corroboration | Conflict → `NoConsensus` |
|---|---|---|
| Germline | Normal depth `>= 20`, ALT `>= 5`, AF `>= 0.2` | Normal depth `>= 60` with ALT `= 0` |
| Reference | Normal and tumor depth `>= 60`, ALT `= 0` | Either normal or tumor depth `>= 10`, ALT `>= 3`, AF `> 0.05` |

Corroborators are recorded as `corroborated:<callers>`; otherwise the reason
is `native_only`. Missing or invalid read evidence leaves the nomination as
native-only; it does not invent support.

### 6.3 Union precedence

For each exact allele:

```text
if stage baseline label == Somatic:
    Somatic                      # unchanged, precedence over any native label
elif native label == Germline:
    Germline
elif native label == Reference:
    Reference
else:
    NoConsensus
```

Consequences:

* The Somatic allele set is exactly the declared stage baseline; the tool
  computes the invariant and fails if any Somatic allele is added or removed.
* A native negative that conflicts with a Somatic baseline is recorded as
  `THREE_CLASS_REVIEW_REASON=native_negative_conflict`; it does not relabel the
  Somatic record.
* A baseline Germline/Reference is not allowed to override a native negative;
  the native DNA nomination is the source of negative labels.
* Artifact and RNAedit are not carried as labels; they resolve to a native
  Germline/Reference label if one is nominated, otherwise to `NoConsensus`.
* `NoConsensus` is never exported as a negative class.

### 6.4 Invariants and annotations

The following records are added to every output:

| Field | Meaning |
|---|---|
| `THREE_CLASS_POLICY` | `separated_three_class_v2` |
| `THREE_CLASS_BASELINE_FILTER` | stage baseline class |
| `THREE_CLASS_NATIVE_FILTER` | native DNA candidate class, `MISSING` if unavailable |
| `THREE_CLASS_BASELINE_RATIONALE` | original baseline rationale |
| `THREE_CLASS_NATIVE_RATIONALE` | native nomination rationale |
| `THREE_CLASS_REVIEW_REASON` | `none`, `native_negative_conflict`, `common_population_af`, `invalid_population_af`, `canonical_editing_without_dna_somatic`, or `dna_verification_*` |
| `TRAINING_ELIGIBLE` | `NO` |
| `UNIFIED_FILTER` | current candidate class |
| `CLASSIFICATION_RATIONALE` | `policy:separated_three_class_v2\|decision:...\|class:...` |

For non-Somatic labels, `RESCUE_PROMOTED`, `PASSES_CONSENSUS_DNA`, and
`PASSES_CONSENSUS_RNA` are forced to `NO`; negative records cannot carry
positive rescue flags.

The tool checks:

* input SHA-256 values match the declared baseline/native hashes;
* the baseline and native VCFs are sampleless and not recursively labeled;
* contig dictionaries and INFO definitions are compatible;
* every record has exactly one biological label and explicit ALT alleles;
* Somatic membership mismatches are zero;
* inputs and code are unchanged at the end;
* the output is written atomically and tabix-indexed.

---

## 7. Cohort execution and integrity controls

### 7.1 Runner and validation gate

The wrapper is `examples/seq2neo/run_three_class_cohort.sh`; the driver is
`examples/seq2neo/scripts/run_refined_cohort.py`. The wrapper supports:

```bash
bash examples/seq2neo/run_three_class_cohort.sh --prepare
bash examples/seq2neo/run_three_class_cohort.sh --pilot
bash examples/seq2neo/run_three_class_cohort.sh --execute --approve-pilot
```

`--approve-pilot` acknowledges a reviewed execution pilot; it does not grant
biological training approval.

Before any candidate generation, the driver loads
`docs/validation/separated_three_class_v2_20260919/summary.json` and fails
closed unless:

* `policy == separated_three_class_v2`;
* candidate execution checks pass and biological training approval is false;
* all three validation datasets (`seqc2_wes_ll`, `seqc2_wgs_il`,
  `hg008_wgs`) have all three stages (`consensus`, `first`, `realignment`)
  with Somatic parity true;
* negative-collision coverage is present;
* every validated code file listed in the summary matches its current
  SHA-256; and
* every archived validation evidence file matches its SHA-256.

The driver also checks all 66 input sets for readable indexed VCFs, reference
dictionary compatibility, the DeepSomatic native GQ schema, and the rescue
annotation schema (`GNOMAD_AF`, `REDI_CANONICAL`). It refuses inputs inside the
output/work namespace and refuses a rescue VCF that already carries
`GATE_POLICY`.

### 7.2 Per-sample command sequence

For each sample, the driver:

1. normalizes the three DNA caller VCFs with `bcftools norm`;
2. runs the refined DNA consensus (`run_consensus_vcf.py
   --experimental-refined-native`);
3. runs the gated realignment rescue (`apply_refined_rescue.py
   --alignment-round realignment`) with the six caller VCFs and the annotated
   rescue;
4. runs the native three-class consensus (`run_consensus_vcf.py
   --experimental-refined-native --experimental-three-class`);
5. runs `apply_three_class_labels.py` twice — `--stage consensus` against the
   DNA consensus and `--stage realignment` against the final rescue;
6. runs `audit_refined_label_contract.py` on both final candidate VCFs;
7. verifies source hashes, code hashes, and the validation gate; writes
   `completion.json` and publishes only hash-matching artifacts.

Execution is bounded to three workers, each with a 16 GiB address-space cap
(`prlimit --as=...`), single-threaded numeric libraries, and a separate work
namespace. The full 66-sample run started 2026-09-19 13:52:06 and finished
2026-09-21 01:46:15 Asia/Shanghai (about 35 h 54 min), including three reused
pilots.

### 7.3 Resume and immutability

A sample is reused only when its `state.json` has
`status=candidate_complete_not_training_approved`, the same policy identity,
the same source hashes, the same code hashes, and output hashes that still
match. Changed code, manifest, reference, or validation gate requires a new
output namespace. Failed attempts are retained. A global lock prevents two
cohort drivers from sharing a namespace.

No mapping, variant calling, RNA realignment, or fresh VEP is performed. The
original caller VCFs, rescues, BAMs, references, indexes, and prior outputs
are read-only.

### 7.4 Structural audits

`examples/seqc2/scripts/audit_refined_label_contract.py` performs a bounded
read-only audit of every final VCF:

* exactly 8 columns;
* valid biological FILTER label;
* `UNIFIED_FILTER == FILTER`;
* `CLASSIFICATION_RATIONALE` present and consistent with the class;
* for gated rescue records, the percent-encoded source snapshot matches the
  output allele;
* positive flags (`RESCUE_PROMOTED`, `PASSES_CONSENSUS_DNA`) are not set on
  negative labels;
* promoted records have at least two RNA callers, a DNA nominator, and a
  biallelic SNP;
* source hash unchanged during the audit.

All 132 cohort audits (2 per sample) reported no issues.

---

## 8. Release construction

### 8.1 Candidate export (66 samples)

After the cohort run, the candidate exporter
`examples/seq2neo/scripts/build_refined_rerun_artifacts.py` produces:

* `exports/manifest.tsv` — 66 sample paths;
* `exports/summary.json` — per-sample class counts;
* `variant_parquet/three_class_candidates.parquet` — 15,862,893 rows;
* `variant_parquet/refined_three_class_manifest.parquet` — 66 sample rows.

This candidate export is **not** the training release. It still contains the
three historically excluded samples and pre-approval eligibility flags.

### 8.2 63-sample selection

`examples/seq2neo/scripts/prepare_v2_training_handoff.py` audits the immutable
candidate export and writes the review subset. It:

* excludes `PRJNA298330_4032`, `PRJNA298376_4081`, `PRJNA298376_4255`;
* quarantines Somatic records with an explicit conflict review reason —
  3,462 common-population-AF conflicts and 2 native-class conflicts, 3,464
  total;
* retains native Germline/Reference labels without imposing the 299-read
  negative-evidence gate;
* leaves `training_eligible=false` and `training_label_vcf` empty;
* reproduces four native negative nominations per class for each of the three
  stage samples and the three excluded samples (48 checks) against the indexed
  DeepSomatic VCFs.

Outputs under `handoff_review_20260921/`:

| File | Content |
|---|---|
| `cohort63.review.parquet` | 63 samples, 14,342,597 annotation-rich variant rows |
| `cohort63.review.tsv` | 63-row sample manifest with alignment paths |
| `three_samples.review.parquet` / `.tsv` | three-sample execution/test subset |
| `audit.json` | input/output hashes, per-sample counts, 48 native checks |

The release approval is recorded separately in
`cohort63_handoff_tools_20260921/RELEASE_APPROVAL.json` (also mirrored at
`docs/validation/three_class_cohort_20260921/RELEASE_APPROVAL.json`). It
approves the exact hash-bound selection for 58 train-pool samples and keeps 5
samples reserved for held-out evaluation only.

### 8.3 Class composition and splits

Released classes:

| Class | Records | Share |
|---|---:|---:|
| Somatic | 28,241 | 0.197% |
| Germline | 1,522,528 | 10.615% |
| Reference | 12,791,828 | 89.188% |
| **Total** | **14,342,597** | 100% |

Variant types: SNV 14,239,387; insertion 55,845; deletion 47,365. Reference
labels in the candidate export were SNP-only; negative indels are nominations
without haplotype-aware evidence approval.

Loader convention: `Reference = 0`, `Germline = 1`, `Somatic = 2`. VCF POS is
one-based.

Chromosome split (58 train-pool samples; reserved samples are isolated at the
sample level):

| Split | Chromosomes | Somatic | Germline | Reference | Total |
|---|---|---:|---:|---:|---:|
| train | chr2–chr20 plus chrX/chrY/chrM and other contigs | 22,723 | 1,215,023 | 10,484,649 | 11,722,395 |
| validation | chr21, chr22 | 781 | 54,603 | 470,553 | 525,937 |
| test | chr1 | 2,383 | 129,156 | 1,156,963 | 1,288,502 |

The 5 reserved samples contribute 805,763 additional records and are excluded
from all three split rows. The approval sidecar conservatively flags other
contigs as "not silently admitted to training"; the loader guide records an
explicit decision to route chrX/chrY/chrM and unrecognized contigs to train.
For a manuscript, report the exact rule used by the model loader and do not
silently pool contigs.

### 8.4 Hash pins

| Artifact | SHA-256 |
|---|---|
| `cohort63.review.parquet` | `8e61c3c73b51cbca095b0da26e34f76b5adfe80c594723acaaedf4d740662a6d` |
| `cohort63.review.tsv` | `05602cf063e96e15d9c4c9485a854446c79d0d8d39c8fc68e9e7bf3664ac4cdc` |
| `train_pool.review.json` | `499f9fbc9e03b7bd4aa5b26fe2a475acb0bf54bcdcda29ab1325afab7071b11c` |
| `reserved.review.json` | `219c9fd8c1e0da700636b7963a84a256914cd7f27243477ac78f509725838843` |
| Verification `report.json` | `eb6f11ef47e8c7c2e9c32853de2843894c98fa68d640f6dbb8d4b96a3cb554b8` |

The release is only the hash-bound selection. A directory existing is not a
successful release.

---

## 9. Validation evidence

### 9.1 Somatic parity and benchmark metrics

The policy was validated on three independent datasets and all three stages
(DNA consensus, first rescue, realignment rescue):

| Dataset | Truth | Domains |
|---|---|---|
| `seqc2_wes_ll` | SEQC2/UKB truth | UKB + MedExome |
| `seqc2_wgs_il` | SEQC2/UKB truth | UKB + MedExome |
| `hg008_wgs` | GIAB smvar v0.3 tumorvariants | UKB + MedExome |

In all nine stage outputs, the Somatic allele set exactly matched the declared
established baseline; SNP, indel, and aggregate metrics were identical on both
sides. The three-class layer therefore did not change Somatic membership.

Selected F1 values (full TP/FP/FN tables in
`docs/validation/separated_three_class_v2_20260919/README.md`):

| Domain | Dataset | SNP F1 consensus → realignment | Indel F1 consensus → realignment |
|---|---|---:|---:|
| UKB | `seqc2_wes_ll` | 0.6226 → 0.6268 | 0.5882 → 0.5882 |
| UKB | `seqc2_wgs_il` | 0.9717 → 0.9717 | 0.8901 → 0.8901 |
| UKB | `hg008_wgs` | 0.9671 → 0.9637 | 0.5750 → 0.5750 |
| MedExome | `seqc2_wes_ll` | 0.8015 → 0.8056 | 0.7500 → 0.7500 |
| MedExome | `seqc2_wgs_il` | 0.9171 → 0.9171 | 0.8923 → 0.8923 |
| MedExome | `hg008_wgs` | 0.9315 → 0.9315 | 0.4533 → 0.4533 |

These metrics describe the established refined Somatic policy, not a new
improvement from the three-class layer. HG008 had already been inspected and
is not an untouched holdout; rescue did not universally improve the DNA
baseline (for example, the HG008 UKB SNP F1 is slightly lower after
realignment).

### 9.2 Negative-evidence pilots

The policy validation included deterministic, truth-blind 128-SNP-per-class
pilots. They reported:

| Dataset | Germline supported / usable | Reference supported / usable |
|---|---:|---:|
| `seqc2_wes_ll` | 57 / 126 | 0 / 128 |
| `seqc2_wgs_il` | 51 / 126 | 0 / 128 |
| `hg008_wgs` | 71 / 128 | 0 / 128 |

Reference support required zero ALT/other observations and at least 299
observations in each DNA sample (the 1% detection limit at 95% confidence
under an idealized independence model). The zero Reference yield is a coverage
limitation, not a license to lower the threshold or label non-Somatic sites as
Reference. These are evidence-retention counts, not class-accuracy estimates.

The cohort release did **not** impose the 299-read gate on its native negatives;
it retains them as weak labels with `native_negative_requires_paired_validation`
review reasons. The pilot results are a policy check, not a certification of
the release's negative labels.

### 9.3 Cohort-scale checks

* 66/66 samples completed; zero failed samples.
* 132 structural audits; no issues.
* 132 separated-label reports: zero Somatic membership mismatches.
* 66 completion records match the frozen policy identity and code hashes.
* Candidate export: 66 samples, 15,862,893 rows; every row verified.
* Exact Somatic comparison: 132 stage pairs, zero added or removed alleles.
* Release: 63 samples, 14,342,597 rows; full ordered allele/class hash
  roundtrip against the review VCFs; source checksums unchanged.
* 189 alignment entries present; BAM sizes checked, not whole-BAM content
  hashes.

---

## 10. Limitations and open items

1. **Weak labels, not truth.** The release is workflow-derived supervision.
   The approval is a scoped acceptance of a weak-label release, not
   independent biological truth certification.
2. **Somatic conflicts quarantined, not resolved.** 3,464 Somatic records
   (3,462 common-AF, 2 native-class) are excluded from the release; their
   biological status remains unresolved. The remaining Somatic labels carry a
   generic label-QC flag and were not individually adjudicated. An automated
   label-QC gate exists (`bin/label_qc.py`, `bin/label_qc_config.json`); it was
   not applied to this release and remains an open item.
3. **Negative labels are not genotype truth.** Germline/Reference labels come
   from DeepSomatic native class plus read corroboration. Reference support at
   the 299-read gate was zero in all three pilots; Germline support was
   partial. No cohort-wide BAM evidence was collected for the release.
4. **Negative indels are not haplotype-validated.** Indel negatives retain
   native provenance but are withheld from negative-evidence approval.
5. **Annotations are inherited, not refreshed.** The cohort rerun did not run
   VEP; the 2026-09-16 preflight recorded 0/66 rescue VCFs with VEP CSQ. A
   manuscript that requires refreshed consequence annotation must run a
   separately verified VEP stage.
6. **Three samples excluded.** `PRJNA298330_4032`, `PRJNA298376_4081`, and
   `PRJNA298376_4255` remain excluded; successful regeneration did not clear
   their historical anomalies.
7. **Five samples reserved.** They are in the 63-sample file but must not be
   used for training.
8. **Class imbalance.** Somatic is 0.197% of records. Balanced sampling and
   coverage filters determine usable model examples; record quantity does not
   certify label accuracy.
9. **NoConsensus/Artifact/RNAedit are absent from the export.** They cannot be
   treated as Reference or as negative examples.
10. **Split ambiguity for non-standard contigs.** The approval sidecar and the
    training guide differ in wording for chrX/chrY/chrM/other; use the
    loader's recorded decision and document it.

---

## 11. Reproduction and agent quick reference

### 11.1 Commands

Prepare only:

```bash
bash examples/seq2neo/run_three_class_cohort.sh --prepare
```

Run the three configured pilots:

```bash
bash examples/seq2neo/run_three_class_cohort.sh --pilot
```

Run the cohort after reviewing the pilots:

```bash
bash examples/seq2neo/run_three_class_cohort.sh --execute --approve-pilot
```

Export the 66-sample candidate table (pre-approval; not the training release):

```bash
.venv/bin/python examples/seq2neo/scripts/build_refined_rerun_artifacts.py \
  --source-manifest /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/data/processed/sample_manifest.tsv \
  --prior-summary examples/seq2neo/data/processed/refined_native_v2_20260917/summary.json \
  --output-root /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919 \
  --outdir /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919/exports \
  --parquet /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919/variant_parquet/three_class_candidates.parquet
```

Build the 63-sample review handoff (fresh destination; refuses overwrite):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 prlimit --as=17179869184 -- \
  .venv/bin/python examples/seq2neo/scripts/prepare_v2_training_handoff.py \
  --source-root /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919 \
  --outdir <fresh>/handoff_review_YYYYMMDD
```

Build the minimal review VCFs:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 prlimit --as=17179869184 -- \
  .venv/bin/python examples/seq2neo/scripts/build_v2_model_review_bridge.py \
  --cohort --handoff <fresh>/handoff_review_YYYYMMDD \
  --split-manifest <path>/sample_split.tsv \
  --outdir <fresh>/cohort63_model_review
```

### 11.2 Paths

| Purpose | Path |
|---|---|
| Cohort output root | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919` |
| Final labels per sample | `<root>/<SAMPLE>/attempt001/three_class.rescue.vcf.gz` |
| DNA intermediate | `<root>/<SAMPLE>/attempt001/three_class.consensus.vcf.gz` |
| Approved training table | `<root>/handoff_review_20260921/cohort63.review.parquet` |
| Approved sample manifest | `<root>/handoff_review_20260921/cohort63.review.tsv` |
| Approval sidecar | `<root>/cohort63_handoff_tools_20260921/RELEASE_APPROVAL.json` |
| Review VCFs | `<root>/cohort63_model_review_20260921/<SAMPLE>.review.vcf.gz` |
| BAM evidence sidecar | `examples/seq2neo/info_v1_20260922/` |

### 11.3 Do / do not

**Do:**

* use `cohort63.review.parquet` with `RELEASE_APPROVAL.json`;
* preserve the 58/5 train/reserved split;
* apply the chromosome split at the variant level;
* keep `FILTER` as the label contract;
* check the hash pins before training;
* cite the validation archive for Somatic performance and the pilot archive
  for negative-class limitations.

**Do not:**

* train on `variant_parquet/three_class_candidates.parquet` (66 samples,
  pre-approval);
* train on `exports/` or `output_refined_native_v2_20260916`;
* convert `Artifact`, `NoConsensus`, `RNAedit`, or unselected sites to
  Reference;
* include reserved samples in training;
* treat `TRAINING_ELIGIBLE=NO` as a global approval or a global rejection
  without the sidecar;
* claim Germline/Reference truth or 299-read validation for the release;
* run mapping/calling/VEP for a label-only rerun.

### 11.4 Where to look next

| Question | Document |
|---|---|
| How were labels selected for training? | `examples/seq2neo/docs/TRAINING_DATA_GUIDE.md` |
| What is the candidate policy? | `docs/obsolete/dataset_labelling/SEPARATED_THREE_CLASS_V2.md` |
| How do I rerun the cohort? | `docs/obsolete/dataset_labelling/THREE_CLASS_COHORT_RERUN.md` |
| What was validated and how? | `docs/validation/separated_three_class_v2_20260919/README.md` |
| What is in the 63-sample release? | `docs/validation/three_class_cohort_20260921/COHORT_HANDOFF.md` |
| What are the code-level consensus/rescue rules? | `docs/consensus_vcf_rules.md`, `docs/rescue_vcf_rules.md` |
| What is the dataset inventory? | `docs/DATASET_INVENTORY.md` |

---

## 12. Manuscript methods skeleton

The following is a starting point, not a substitute for the exact rules above.
Bracketed values are placeholders for the authors to confirm.

> **Cohort and sequencing.** We analysed 63 tumour samples across 11 cancer
> types from three public cohorts (PRJNA298310, PRJNA298330, PRJNA298376),
> each with normal DNA, tumour DNA, and tumour RNA sequencing. DNA libraries
> were whole-exome sequenced and aligned to GRCh38 with BWA-MEM
> ([VERSION]); RNA libraries were aligned with STAR ([VERSION]). GATK
> ([VERSION]) MarkDuplicates and BQSR were applied to DNA, and
> SplitNCigarReads to RNA. Somatic variants were called with Mutect2
> ([VERSION]), Strelka2 ([VERSION]), and DeepSomatic ([VERSION]) in
> tumour-normal mode. RNA reads were realigned to candidate regions with
> HISAT2 ([VERSION]) and recalled with the same three callers.
>
> **Ensemble.** Caller VCFs were normalized with bcftools norm ([VERSION];
> left-alignment, REF check, exact-duplicate removal) and combined by exact
> `CHROM:POS:REF:ALT` identity. Within-modality DNA consensus retained
> DeepSomatic `PASS` SNVs or DeepSomatic candidates with `QUAL > 0`, Mutect2
> `TLOD >= 12`, `GERMQ >= 60`, and a Mutect2 filter subset of
> `{PASS, ., contamination, weak_evidence}`; no majority fallback was used for
> SNVs. Indels used native DeepSomatic/Mutect2 evidence rules with a two-caller
> majority fallback. A caller record counted as a support vote only if it was
> non-Artifact, biallelic, and had at least three tumour ALT reads.
> Cross-modality rescue retained the DNA Somatic baseline and admitted new
> Somatic calls only when the existing realignment rescue was Somatic, at
> least one DNA caller nominated the allele, at least two distinct RNA callers
> passed with at least three ALT reads, and no gnomAD AF > 0.001 or canonical
> RNA-editing veto applied.
>
> **Three-class labels.** A separated labeling layer assigned Germline or
> Reference only from explicit DeepSomatic native `GERMLINE`/`RefCall` output
> with `GQ >= 30`, tumour depth `>= 20`, and the class-specific ALT criteria,
> corroborated or contradicted by Mutect2/Strelka2 read evidence. The Somatic
> baseline was preserved exactly; all other alleles were `NoConsensus`.
> The final release contains 28,241 Somatic, 1,522,528 Germline, and
> 12,791,828 Reference records; 3,464 Somatic conflicts were quarantined.
> Labels are workflow-derived weak supervision, not independent genotype
> truth; negative labels were not validated against a Germline/Reference truth
> set, and the 299-read Reference evidence gate was not applied to the release.
>
> **Split and QC.** The 58 train-pool samples were split by chromosome:
> chr1 test, chr21–chr22 validation, chr2–chr20 plus non-standard contigs
> training ([CONFIRM loader rule]); five samples were reserved for held-out
> evaluation. Structural audits verified exact Somatic membership and
> hash-bound provenance; no mapping, calling, realignment, or fresh VEP was
> performed for the label release.

---

## Appendix A — Label and INFO vocabulary

| Label | Meaning in this release |
|---|---|
| `Somatic` | Established refined Somatic baseline, unchanged |
| `Germline` | Native DeepSomatic `GERMLINE` nomination with read corroboration/conflict checks |
| `Reference` | Native DeepSomatic `RefCall` nomination with read corroboration/conflict checks |
| `NoConsensus` | Not a selected Somatic/Germline/Reference candidate; excluded from the export |
| `Artifact` | Caller-level artifact; not carried into the three-class export |
| `RNAedit` | RNA-editing label; not carried into the three-class export |

Key INFO fields: `THREE_CLASS_POLICY`, `THREE_CLASS_BASELINE_FILTER`,
`THREE_CLASS_NATIVE_FILTER`, `THREE_CLASS_REVIEW_REASON`,
`TRAINING_ELIGIBLE`, `UNIFIED_FILTER`, `CLASSIFICATION_RATIONALE`,
`GATE_POLICY`, `GATE_ALIGNMENT_ROUND`, `GATE_DNA_NOMINATORS`,
`GATE_RNA_ELIGIBLE`, `PASSES_CONSENSUS_DNA`, `RESCUED`, `RESCUE_PROMOTED`.

## Appendix B — Code and document map

| Component | Path |
|---|---|
| DNA consensus / native nomination | `bin/run_consensus_vcf.py` |
| Refined SNV/indel policy | `bin/vcf_utils/refined_native_policy.py` |
| Native negative policy | `bin/vcf_utils/three_class_policy.py` |
| Rescue gate | `bin/apply_refined_rescue.py` |
| Rescue gate primitives | `bin/vcf_utils/refined_rescue_policy.py` |
| Three-class union | `bin/apply_three_class_labels.py` |
| Consensus classification | `bin/vcf_utils/classification.py`, `bin/vcf_utils/variant_classifier_unified.py` |
| Aggregation and support votes | `bin/vcf_utils/aggregation.py` |
| Thresholds | `bin/vcf_utils/classification_config.py` |
| Cohort driver | `examples/seq2neo/scripts/run_refined_cohort.py` |
| Candidate export | `examples/seq2neo/scripts/build_refined_rerun_artifacts.py` |
| 63-sample handoff | `examples/seq2neo/scripts/prepare_v2_training_handoff.py` |
| Review VCF bridge | `examples/seq2neo/scripts/build_v2_model_review_bridge.py` |
| Structural audit | `examples/seqc2/scripts/audit_refined_label_contract.py` |
| Label-QC gate (available, not applied to this release) | `bin/label_qc.py`, `bin/label_qc_config.json`, `tests/label_qc/` |
| BAM evidence sidecar | `bin/export_variant_evidence.py`, `examples/seq2neo/docs/COHORT63_INFO_INTEGRATION.md` |
