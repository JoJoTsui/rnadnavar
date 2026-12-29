# Dataset Inventory

Aggregate inventory of every dataset currently staged for this project, with the
attributes a pipeline run or a model loader needs: cohort composition, modality,
whether data is raw FASTQ or aligned BAM, whether a VCF exists (and what kind),
genome build, sizes, and readiness status.

**Snapshot date:** 2026-10-22. Sizes are on-disk and change as downloads/runs
progress. One dataset (`EGAD00001011302`) is still downloading — its section
records the live state and the source of truth to re-read.

**Scope.** Datasets are grouped by role:

| Role | Datasets |
|---|---|
| Weak-label training cohort | [seq2neo](#1-seq2neo--multi-cancer-sra-cohort) |
| Cohort expansion (input only) | [GC](#2-gc--early-onset-gastric-cancer), [HCC](#3-hcc--hepatocellular-carcinoma-in-house), [EGAD00001011302](#4-egad00001011302--nsclc-nivolumab-ca209-153-downloading) |
| External truth benchmarks | [SEQC2](#5-seqc2--somatic-benchmark-hcc1395), [HG008](#6-hg008--nist-somatic-reference), [CASTLE](#7-castle--long-read-cancer-cell-line-panel) |
| Metadata-only, not staged | [CRC](#8-crc--colorectal-cancer-not-staged) |

---

## 0. At a glance

| Dataset | Disease | Source accession | Patients / samples | Modality | FASTQ | BAM | VCF | Size | Status |
|---|---|---|---|---|---|---|---|---|---:|
| `seq2neo` | 11 cancer types (colon/CRC/cholangio/pancreatic/rectal/esophageal/bile-duct/lung/gastric/ampullary/melanoma) | PRJNA298310, PRJNA298330, PRJNA298376 | 66 samples, 63 eligible (59 unique patient numbers) | WES (tumor+normal) + tumor RNA-seq | yes (raw, ~4.6 TB) | yes, 189 (DN/DT/RT) | **yes** — per-caller + consensus/rescue label VCFs + parquet | ~10 TB active (22 TB with history) | September approval covers 58 + 5 reserved. [Current split](EVOSOMATIC_FORMAL_INPUTS.md) uses 29 train + 7 report only. |
| `GC` | Gastric (early-onset, EOGC) | PRJNA505380 (WES), PRJNA508414 (RNA), GSE122401 | 80 patients, 160 WES (80 N/80 T), 160 RNA (80 N/80 T) | WES + RNA-seq | yes (partial: 126 DNA PE runs, 159 RNA PE runs) | yes, 160 BQSR BAM | **no** | ~5.9 TB | 47 linked FASTQ triplets by metadata, two selected for identity checks |
| `HCC` | Hepatocellular carcinoma (in-house) | vendor order IDs (no public accession) | 112 patients; WES 112 N / 109 T, RNA 112 N / 112 T | WES + lncRNA-seq | yes (544 + 224 pairs) | tumor-only, 77 | **yes** — vendor tumor-only Mutect2 (77) + pipeline VCFs (13 patients) | 4.28 TB analysis-ready (4.7 TB on disk) | 109 eligible patients; 13 with pipeline VCFs |
| `EGAD00001011302` | NSCLC, nivolumab trial CA209-153 | EGAD00001011302 / EGAP00001003460 | 70 subjects, 200 samples (164 WXS + 36 RNA) | WES + RNA-seq | yes — **download 57.5 %** | no | no | 1.96 TB expected | **Downloading** (226/400 files) |
| `SEQC2` | Breast cell line HCC1395 / HCC1395BL | SRP162370 (DNA BAMs), PRJNA504037 (RNA) | 8 tumor/normal designs (7 complete) + 3 RNA runs | WGS, WES, FFPE-WES/FFPE-WGS, RNA | yes (3 RNA runs) | yes, 15 | **truth VCF** (sSNV + sINDEL) | 761 GB | Benchmark-ready (FFG pair incomplete) |
| `HG008` | Pancreatic PDAC reference (NIST GIAB) | GIAB somatic (smvar v0.3, stvar-CNV v0.5) | 2 germline groups (HG008-T tumor / HG008-N-D normal), 6 BAMs, p21 DNA+RNA | WGS (Illumina + Element) + RNA | yes (p21) | yes, 6 | **truth VCF** (20,692 smvar; 210 stvar PASS) | ~1.3 TB | Benchmark-ready |
| `CASTLE` | 5 cancer cell-line pairs (breast/lung) | CASTLE | 5 pairs × 3 technologies | WGS HiFi/ONT/Illumina (+HiC) | no | yes, 182 | DeepSomatic benchmark call sets + HC BEDs only | ~26 TB | Reference resource |
| `CRC` | Colorectal | PRJEB61514 (EVA), E-MTAB-12862 (ArrayExpress) | 1,063 tumor/normal pairs | WGS + RNA-seq | no — raw restricted | no | processed SNV/CNV/SV at EVA (not local) | 0 local (~300 TB restricted) | **Not staged** |

Sizes are decimal (1 TB = 10^12 bytes) and additive on disk. `GC/`,
`iseq_neovar_data/`, the `zhanlingmin` RNA tree and `iseq_gc/` describe the
**same** cohort at different stages, so the GC row is a single dataset, not four.
`iseq_gc` is the Aspera downloader workspace, not a dataset in its own right.

"Active" excludes superseded Nextflow `work/` and legacy `output/` trees. For
seq2neo that means raw FASTQ (5.3 TB) + `liuxin/seq2neo/output_1` (4.7 TB, holds
the 189 BAMs and caller VCFs) + label trees (0.3 TB); counting the historical
`work/` and `output/` dirs would put the same tree at ~22 TB.

---

## 1. `seq2neo` — multi-cancer SRA cohort

The [full v5 inventory](EVOSOMATIC_FORMAL_INPUTS.md) covers 29 development
and seven report-only donors selected by the later audit. For paired
development, use the [shared v3 subset](EVOSOMATIC_SEQ2NEO_V3.md#which-manifest-to-use)
of those 29 donors with CASTLE in both arms. Formal Seq2Neo training and
calibration remain on hold.

The two historical test donors remain withheld. The 25 exclusions include
all five September reserves. The original 58 + 5 approval below applies to
the exact September selection. [Model inputs v4](EVOSOMATIC_MODEL_INPUTS_V4.md)
records the earlier pilot.

The only cohort with an approved, pipeline-derived weak-label release. Its
consensus/rescue VCFs are the supervision consumed by downstream models.

### Identity

| Attribute | Value |
|---|---|
| BioProjects | PRJNA298376 (57 samples), PRJNA298330 (8), PRJNA298310 (1) |
| Studies | Prospective procurement of solid tumor tissue (PRJNA298376); immunogenicity of somatic mutations in GI cancers (PRJNA298330); WES + RNA-seq of melanoma (PRJNA298310) |
| Platform | Illumina |
| Samples | 66 manifest rows = 66 `project_patient` combinations; 59 distinct numeric patient IDs; 63 eligible, 3 excluded |
| Modalities | `DN` normal DNA (WES), `DT` tumor DNA (WES), `RT` tumor RNA |
| Genome build | GRCh38 (`Homo_sapiens_assembly38`) |

Disease mix of the 63 eligible samples: colon 19, colorectal 13,
cholangiocarcinoma 9, pancreatic 6, rectal 6, esophageal 3, bile duct 2,
lung 2, ampullary 1, gastric 1, melanoma 1.

The 3 excluded samples (`PRJNA298330_4032`, `PRJNA298376_4081`,
`PRJNA298376_4255`) are TruthQC suspects with RefCall-heavy inputs or
resurrected RNA-only common-AF sites; see
[`RERUN_LABEL_ANOMALY_ANALYSIS.md`](obsolete/dataset_labelling/RERUN_LABEL_ANOMALY_ANALYSIS.md). They are
retained in the manifest but excluded from the release.

### Data forms on disk

| Form | Count / size | Location |
|---|---|---|
| Raw FASTQ (gzip) | 688 files / 346 runs / ~4.6 TB (raw tree 5.3 TB also holds some uncompressed `.fastq` and `.bam`) | `/t9k/mnt/WorkSpace/data/raw_data/PRJNA298310_Melanoma`, `PRJNA298330`, `PRJNA298376` |
| Aligned BAM (DN/DT/RT) | 189 BAM + index / 2.09 TB | per-sample pipeline outputs under `/t9k/mnt/WorkSpace/data/ngs/{liuxin,xuzhenyu}/seq2neo/` (paths in the manifest) |
| Per-caller VCFs | 6 per sample (378 total) — `{mutect2,deepsomatic,strelka}` × `{DNA,RNA}`, normalized | same per-sample output trees |
| Consensus + rescue label VCFs | 1 consensus + 1 rescue per sample, 8-column (no sample column) | `output_three_class_v2_20260919/<sample>/attempt001/` |
| Training parquet | `cohort63.review.parquet` — 14,342,597 rows | `examples/seq2neo/output_three_class_v2_20260919/handoff_review_20260921/` |
| BAM-derived evidence sidecar | 63 samples, same 14,342,597 rows, DN/DT/RT evidence recomputed from BAMs | `examples/seq2neo/info_v1_20260922/` |

Manifest: `examples/seq2neo/data/processed/sample_manifest_rerun.tsv`
(66 rows) and the approved release manifest
`output_three_class_v2_20260919/handoff_review_20260921/cohort63.review.tsv`
(63 rows). Every declared BAM, index, caller VCF and label VCF existed at audit
time (189/189 BAMs, 378/378 caller VCFs, 63/63 consensus + rescue).

### Labels

| Attribute | Value |
|---|---|
| Policy | `separated_three_class_v2` |
| FILTER vocabulary | `{Somatic, Germline, Reference, Artifact, NoConsensus, RNAedit}` — frozen label contract for model repos |
| Class counts | Reference 12,791,828 · Germline 1,522,528 · Somatic 28,241 |
| Variant types (approved release) | SNV 14,239,387 · INS 55,845 · DEL 47,365 |
| Split | train chr2–chr20 · validation chr21/chr22 · test chr1 |
| Pool | 58 train-pool samples, 5 reserved (held-out only) |
| Approval | `RELEASE_APPROVAL.json`, 2026-09-21, `training_approved: true`, scoped to the 58+5 split |
| Quarantine | 3,464 approved-as-Somatic records held out (3,462 common-population AF, 2 native-class conflict) — conservative selection, not proven false positives |

For the exact ensemble rules, thresholds, validation evidence, and limitations
behind these labels, see
[`METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md`](METHODS_COHORT63_SEPARATED_THREE_CLASS_V2.md).

### Final label VCF cohort (63 samples)

Each approved sample has exactly two 8-column label VCFs plus a `.tbi` in the
shared root:

```
output_three_class_v2_20260919/<sample_id>/attempt001/three_class.consensus.vcf.gz
output_three_class_v2_20260919/<sample_id>/attempt001/three_class.rescue.vcf.gz
```

126 VCFs, 64.8 GB total excluding `.tbi` (66 sample directories exist; the 3
excluded samples also have VCFs but are outside the release). The release
parquet is rescue-derived and the arithmetic closes: rescue Somatic 31,705 −
3,464 quarantined = 28,241 parquet Somatic, while Reference (12,791,828) and
Germline (1,522,528) match the parquet exactly. The consensus VCF additionally
carries the `NoConsensus` sites (85.3 M) that the parquet drops.

Per-sample counts below are `bcftools query -f '%FILTER\n'`; the parenthesised
number is the `Somatic` FILTER count, not the record total. `Set` is the manifest
`set_number` (delivery batch) and `MB` is the combined size of the two VCFs. The
5 reserved samples are `PRJNA298310_3812`, `PRJNA298376_4166`,
`PRJNA298376_4214`, `PRJNA298376_4231`, `PRJNA298376_4242`.

| Sample | Disease | Set | Pool | Consensus recs (Somatic) | Rescue recs (Somatic) | MB (both) |
|---|---|---:|---|---:|---:|---:|
| `PRJNA298310_3812` | Melanoma | 3 | reserved | 90,611 (626) | 189,146 (630) | 99 |
| `PRJNA298330_3812` | Bile duct | 3 | train | 357,856 (174) | 363,217 (174) | 229 |
| `PRJNA298330_3942` | Rectal | 4 | train | 381,017 (467) | 459,789 (470) | 261 |
| `PRJNA298330_3948` | Esophageal | 3 | train | 447,087 (295) | 1,102,413 (296) | 414 |
| `PRJNA298330_3978` | Bile duct | 3 | train | 371,349 (261) | 379,601 (261) | 234 |
| `PRJNA298330_3995` | Colon | 2 | train | 406,301 (177) | 411,313 (177) | 250 |
| `PRJNA298330_4007` | Colon | 2 | train | 416,833 (408) | 420,648 (408) | 257 |
| `PRJNA298330_4096` | Pancreatic | 4 | train | 1,838,200 (231) | 2,450,572 (232) | 1,224 |
| `PRJNA298376_3812` | Cholangiocarcinoma | 3 | train | 93,797 (216) | 258,486 (216) | 120 |
| `PRJNA298376_3942` | Colon | 2 | train | 558,860 (1,127) | 660,926 (1,129) | 525 |
| `PRJNA298376_3948` | Esophageal | 3 | train | 357,614 (1,879) | 1,010,020 (1,881) | 410 |
| `PRJNA298376_3971` | Colon | 2 | train | 1,239,626 (605) | 1,376,500 (607) | 791 |
| `PRJNA298376_3978` | Cholangiocarcinoma | 3 | train | 85,096 (286) | 258,051 (288) | 111 |
| `PRJNA298376_3995` | Colon | 2 | train | 89,844 (208) | 314,884 (209) | 126 |
| `PRJNA298376_4007` | Colon | 2 | train | 376,872 (607) | 501,177 (609) | 325 |
| `PRJNA298376_4060` | Colorectal | 1 | train | 903,426 (238) | 1,402,303 (239) | 668 |
| `PRJNA298376_4069` | Pancreatic | 4 | train | 1,831,975 (247) | 2,702,253 (248) | 1,282 |
| `PRJNA298376_4071` | Colon | 2 | train | 6,696,537 (582) | 7,064,206 (589) | 3,879 |
| `PRJNA298376_4072` | Colorectal | 1 | train | 2,552,225 (265) | 3,568,846 (265) | 1,711 |
| `PRJNA298376_4077` | Cholangiocarcinoma | 3 | train | 8,710,920 (179) | 9,345,403 (179) | 5,052 |
| `PRJNA298376_4090` | Colon | 2 | train | 1,668,521 (522) | 2,211,706 (522) | 1,115 |
| `PRJNA298376_4095` | Colorectal | 1 | train | 4,032,651 (282) | 4,341,388 (294) | 2,540 |
| `PRJNA298376_4110` | Cholangiocarcinoma | 3 | train | 3,041,850 (361) | 3,097,681 (361) | 1,758 |
| `PRJNA298376_4112` | Cholangiocarcinoma | 3 | train | 1,609,571 (3,050) | 1,857,768 (3,056) | 1,016 |
| `PRJNA298376_4115` | Colon | 2 | train | 592,373 (482) | 680,755 (482) | 396 |
| `PRJNA298376_4145` | Pancreatic | 4 | train | 1,604,494 (239) | 1,997,255 (244) | 1,073 |
| `PRJNA298376_4151` | Colon | 2 | train | 1,567,914 (351) | 1,706,439 (351) | 998 |
| `PRJNA298376_4160` | Colon | 2 | train | 2,507,170 (467) | 2,895,471 (472) | 1,580 |
| `PRJNA298376_4166` | Lung | 4 | reserved | 1,315,324 (599) | 1,666,634 (600) | 855 |
| `PRJNA298376_4196` | Colon | 2 | train | 2,588,130 (564) | 2,652,690 (564) | 1,686 |
| `PRJNA298376_4200` | Cholangiocarcinoma | 3 | train | 1,284,412 (211) | 1,884,800 (215) | 897 |
| `PRJNA298376_4203` | Cholangiocarcinoma | 3 | train | 1,302,365 (261) | 1,592,990 (261) | 848 |
| `PRJNA298376_4207` | Colorectal | 1 | train | 1,105,098 (111) | 1,264,314 (111) | 685 |
| `PRJNA298376_4214` | Lung | 4 | reserved | 871,792 (411) | 1,422,866 (428) | 663 |
| `PRJNA298376_4220` | Cholangiocarcinoma | 3 | train | 1,275,131 (492) | 1,449,465 (498) | 874 |
| `PRJNA298376_4228` | Colon | 2 | train | 1,108,477 (667) | 1,389,318 (671) | 813 |
| `PRJNA298376_4231` | Ampullary | 3 | reserved | 900,633 (324) | 1,020,564 (324) | 566 |
| `PRJNA298376_4232` | Colorectal | 1 | train | 2,031,908 (186) | 2,232,143 (187) | 1,285 |
| `PRJNA298376_4236` | Colon | 2 | train | 863,795 (457) | 1,113,786 (457) | 574 |
| `PRJNA298376_4239` | Rectal | 4 | train | 4,245,543 (307) | 4,315,068 (308) | 2,594 |
| `PRJNA298376_4242` | Gastric | 4 | reserved | 2,324,194 (646) | 2,413,715 (646) | 1,355 |
| `PRJNA298376_4245` | Colon | 2 | train | 3,042,623 (418) | 3,664,662 (419) | 2,025 |
| `PRJNA298376_4246` | Colon | 2 | train | 2,043,694 (560) | 2,315,666 (568) | 1,398 |
| `PRJNA298376_4247` | Pancreatic | 4 | train | 2,655,667 (431) | 3,056,508 (437) | 1,816 |
| `PRJNA298376_4252` | Colorectal | 1 | train | 918,129 (883) | 1,292,432 (892) | 630 |
| `PRJNA298376_4257` | Rectal | 4 | train | 1,918,949 (480) | 2,184,806 (481) | 1,262 |
| `PRJNA298376_4259` | Colon | 2 | train | 1,139,794 (703) | 1,248,357 (703) | 795 |
| `PRJNA298376_4262` | Colorectal | 1 | train | 951,160 (370) | 1,154,266 (372) | 630 |
| `PRJNA298376_4263` | Colon | 2 | train | 2,984,349 (297) | 3,242,723 (300) | 1,886 |
| `PRJNA298376_4264` | Esophageal | 3 | train | 1,212,704 (560) | 1,436,480 (566) | 866 |
| `PRJNA298376_4265` | Pancreatic | 4 | train | 1,290,445 (444) | 1,479,934 (451) | 862 |
| `PRJNA298376_4266` | Colon | 2 | train | 965,701 (650) | 1,134,580 (658) | 678 |
| `PRJNA298376_4268` | Colorectal | 1 | train | 1,375,033 (518) | 1,566,922 (527) | 936 |
| `PRJNA298376_4270` | Pancreatic | 4 | train | 1,012,395 (302) | 1,198,596 (309) | 646 |
| `PRJNA298376_4271` | Colorectal | 1 | train | 1,818,886 (379) | 2,301,129 (384) | 1,181 |
| `PRJNA298376_4272` | Cholangiocarcinoma | 3 | train | 1,387,340 (477) | 1,775,086 (491) | 966 |
| `PRJNA298376_4273` | Rectal | 4 | train | 1,695,506 (497) | 1,987,769 (501) | 1,132 |
| `PRJNA298376_4274` | Rectal | 4 | train | 1,957,267 (770) | 2,149,977 (782) | 1,184 |
| `PRJNA298376_4275` | Colorectal | 1 | train | 1,433,183 (546) | 2,020,384 (546) | 1,009 |
| `PRJNA298376_4278` | Colorectal | 1 | train | 1,536,518 (523) | 1,883,593 (528) | 1,044 |
| `PRJNA298376_4283` | Colorectal | 1 | train | 805,156 (459) | 968,634 (460) | 536 |
| `PRJNA298376_4284` | Colorectal | 1 | train | 853,202 (491) | 1,053,434 (495) | 578 |
| `PRJNA298376_4285` | Rectal | 4 | train | 1,046,148 (675) | 1,113,318 (676) | 633 |
| **Total (63)** | | | | **99,691,241** (31,501) | **117,675,826** (31,705) | **64.8 GB** |

`PRJNA298376_4166` carries the verbose ENA title
("Tumor DNA sample from lung of a human female participant") in `disease`;
normalized to Lung here.

**Approval caveat.** `cohort63.review.tsv` per-row columns
(`candidate_status = candidate_not_training_approved`,
`label_qc_verdict = NOT_APPROVED`, `handoff_status = review_ready_not_training_approved`)
are immutable pre-approval snapshots. The approval is carried by the hash-bound
sidecar, not by those columns. `training_label_vcf` is empty in the TSV; the
label artifact is the release parquet + the per-sample consensus/rescue VCFs.

**Location caveat.** The repo copy of `output_three_class_v2_20260919/` holds the
handoff/review artifacts (~840 MB) but **not** the per-sample VCF trees; those
live in the shared root
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/pipeline/rnadnavar/examples/seq2neo/output_three_class_v2_20260919/`.
The TSV paths point at the shared root.

Re-consensus without re-calling: `docs/RECONSENSUS_RERUN.md`
(`examples/seq2neo/scripts/run_reconsensus_rerun.py` /
`run_reconsensus_cohort.py`). Re-consensus output: `output_reconsensus/` (80 GB).

---

## 2. `GC` — early-onset gastric cancer

Korea University EOGC proteogenomic cohort (Mun et al., *Cancer Cell* 2019).
Four storage trees describe one 80-patient cohort at different stages: processed
BAM/RSEM (`GC/`), completed DNA FASTQ (`iseq_neovar_data/`), completed RNA FASTQ
(`zhanlingmin/`), and the Aspera downloader workspace (`iseq_gc/`).

### Identity

| Attribute | Value |
|---|---|
| BioProjects | PRJNA505380 (DNA WES), PRJNA508414 (RNA-seq); GEO GSE122401 (RNA), SRA SRP170750 / SRP172499 |
| Platform | Illumina HiSeq 2500, paired-end |
| Patients | 80 (`Pat1`–`Pat80` in the processed tree; lab IDs such as `13N`, `2397T` in the RNA tree) |
| Samples | 160 WES (80 N + 80 T); 160 RNA (80 N + 80 T) |
| Genome build | GRCh38 (BAM header `chr1 = 248,956,422`) |

### Data forms on disk

| Form | Count / size | Location |
|---|---|---|
| DNA-WES BQSR BAM + BAI | 160 BAM / 1.82 TB | `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/GC/WES/Pat{n}{N,T}.sorted.markdup.BQSR.bam` |
| RNA RSEM normalized matrices | 320 files / 173 MB (160 samples × `genes` + `isoforms` or `genes_isoforms`) | `.../GC/RNA/GSM{acc}_{id}{N,T}_rsem_*_normalized_results.txt.gz` |
| DNA raw FASTQ | 286 files / 160 runs / 2.0 TB — 126 complete PE runs + 34 single-file runs | `.../iseq_neovar_data/fastq_files/DNA/SRR{acc}_{1,2}.fastq.gz` |
| RNA raw FASTQ | 319 files / 160 runs / 1.9 TB — 159 complete PE runs + 1 single-end | `/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/Data/GC/fastq_files/RNA/` |

**`iseq_gc/` is not a separate dataset.** It is the ENA/Aspera downloader
workspace for this same cohort (`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/iseq_gc/`,
5.1 GB total):

| Item | Content |
|---|---|
| ENA metadata | `PRJNA505380.metadata.tsv` and `PRJNA508414.metadata.tsv` — 160 runs each, **100 % identical accession sets** to `iseq_neovar_data/fastq_files/DNA` and `zhanlingmin/.../RNA` |
| Test download | `fastq_files/test/SRR8281385_{1,2}.fastq.gz` — 4.35 GB, one RNA run, byte-identical in size to the copy already in `zhanlingmin/.../RNA` (the only sequence data here) |
| Abandoned partials | `SRR8281322_{1,2}.fastq.gz.partial` — 0 bytes + `.aspera-ckpt` markers |
| CRC metadata | `fastq_files/CRC/PRJEB61514_analysis_metadata.json` — 820 KB, no sequence |

The completed FASTQs were downloaded into the `iseq_neovar_data` and
`zhanlingmin` trees; `iseq_gc` contributes no additional usable reads.

### VCFs

The original `GC/` tree has no caller, consensus or truth VCFs.
The [two-donor pilot](EVOSOMATIC_GC_PILOT.md) keeps its new calls under
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_gc_two_20261213/`.
These files supply candidate evidence only.

### Cross-project identity

The [two-donor pilot](EVOSOMATIC_GC_PILOT.md) supersedes the July metadata-only
conclusion below. The GEO supplementary filenames provide the missing link
between GSM accessions and DNA lab aliases. GEO titles pair the tissues by donor.
The resulting 80 links yield 47 complete paired-end DN, DT and RT sets by
filename and size. Only two sets have passed the full FASTQ checksum check.
Use the frozen allocation and require a sequence identity check before use.

The raw-FASTQ readiness audit
(`/t9k/mnt/WorkSpace/data/ngs/liuxin/check_gc/gc_program_ready/run_20260729_174503/`)
reports **0 patients eligible** for the `DN + DT + RT` rule:

- 126 complete DNA PE runs, 159 complete RNA PE runs, 35 single-file runs
  excluded (`11_summary.txt`).
- DNA and RNA come from two BioProjects whose BioSamples share **no**
  subject/patient identifier (`gc_cross_project_sample_mapping/.../07_summary.txt`:
  159 subject attributes, 0 shared values), so that audit could not join the projects.
- The audit's DNA tissue classifier assigned all 126 DNA runs to **DT**; no
  `DN` DNA runs were identified from the ENA alias/title metadata
  (`06_classified_pe_runs.tsv`: 126 DNA→DT, 79 RNA→RN, 80 RNA→RT). Sample
  aliases ending in `N` (e.g. `257N`) were nevertheless classified tumor from
  the experiment-title keyword.

The processed BQSR BAM tree supplies an independent check on the mapping
between raw WES runs and the older donor identifiers. These are additional
representations of the same donors.

The `GC/RNA` RSEM matrices are expression values, not reads — they cannot enter
the variant pipeline.

---

## 3. `HCC` — hepatocellular carcinoma (in-house)

112-patient paired tumor/normal cohort delivered by a sequencing vendor. There
is **no public repository accession**; all `study_accession` values are vendor
order IDs (`H401…`/`X401…`, Novogene-style) or the collaborator label `JLU`.

### Identity

| Attribute | Value |
|---|---|
| Patients | 112 |
| WES | 221 sample labels (112 N + 109 T), 544 FASTQ pairs, 2.95 TB |
| lncRNA-seq | 224 sample labels (112 N + 112 T), 224 FASTQ pairs, 1.33 TB |
| Complete multi-omics | 109 patients (DNA + RNA, N + T) |
| Naming | `z`-prefixed vendor IDs (`z10395T`) and `G`-prefixed JLU IDs (`G1907N`); N and T of a patient can sit in different delivery batches |
| Genome build | GRCh38 (`z12495T.final.bam` header: `chr1 = 248,956,422`) |

### Data forms on disk

| Form | Count / size | Location |
|---|---|---|
| WES raw FASTQ | 1,128 `fq.gz` (564 pairs) on disk; analysis manifest keeps 1,088 files / 544 pairs after excluding duplicate copies | `.../HCC/WES/<batch>/01.RawData/z{id}{N,T}/` |
| lncRNA raw FASTQ | 448 `fq.gz` / 224 pairs / 1.33 TB | `.../HCC/lncRNA/{JLU,X401…}/` |
| Tumor-only BAM | 77 `z{id}T.final.bam` + 77 BAI / 0.31 TB | `.../HCC/WES/<batch>/02.Bam/` |
| Vendor somatic VCF | 154 files / 77 samples — `*.muTect2.somatic.{snv,indel}.vcf` | `.../HCC/WES/<batch>/Somatic_pon/Somatic_{SNV,INDEL}/Vcf/` |
| Vendor "personalized analysis" | additional vendor outputs (not used by this pipeline) | `.../HCC/WES/<batch>/Personalized_Analysis/` |

**No normal BAMs exist.** The 77 aligned BAMs are tumor-only, and the vendor
VCFs are GATK Mutect2 tumor-only calls against a panel of normals
(`Somatic_pon`), not paired somatic calls. A paired run must start from FASTQ
(`--step mapping`).

### Analysis-ready manifest

`/t9k/mnt/WorkSpace/data/ngs/liuxin/hcc_data/01_final_manifest/`:

| File | Content |
|---|---|
| `final_analysis_manifest.tsv` | one row per FASTQ: `modality, source_status, decision, batch, filename, sample, patient, tissue, mate` |
| `final_manifest_summary.json` | WES 544 pairs / RNA 224 pairs / 1,536 files / 4.28 TB; 109 complete multi-omics |
| `MANIFEST_DECISION.txt` | `WES/H401SC22074072/` excluded — 38 files byte-identical (MD5) to `WES/X401SC22074072-Z01-F004/`, plus one duplicate `z8667` pair |

### Pipeline runs

| Root | Samples | State |
|---|---|---|
| `hcc_data/05_seq2neo_hccset1` | 1 attempted | failed (197 s) |
| `hcc_data/06_seq2neo_set5_smoke_v1` | 1 (`HCC_G1907`) | succeeded, 65 GB, full consensus/rescue output |
| `hcc_data/08_seq2neo_singlelane_all31_v1` | 14 attempted | 12 succeeded, 1 failed (`G2320`, no VCF), 1 partial (`G2601`, 1 VCF); 1.2 TB; 61 rescue filtered-stripped VCFs |

Downstream labels for HCC are therefore **partial and unapproved**: 13 of 109
eligible patients have pipeline-derived VCFs (12 complete), none has gone
through the label-QC / release process.

---

## 4. `EGAD00001011302` — NSCLC nivolumab (CA209-153), downloading

### Identity

| Attribute | Value |
|---|---|
| Dataset | EGAD00001011302 (controlled access, policy EGAP00001003460, released 2023-08-18) |
| Title | *Neoantigen Immunogenicity Landscapes and Evolution of Tumor Ecosystems During Immunotherapy with Nivolumab* |
| Trial | CA209-153 / CheckMate 153, NCT02066636 — advanced NSCLC progressing on chemotherapy |
| Technology | Illumina HiSeq 4000; Whole Exome + RNA-seq |
| Subjects | 70 (`Pt1561` … `Pt1851`) |
| Samples | 200 — WXS 164 (64 normal, 58 pre-therapy, 42 on-therapy); RNA 36 (24 pre, 12 on) |
| Files | 400 `fastq.gz`, 1,957,541,154,314 bytes (~1.96 TB) |

The EGA description states that every WXS tumor has a matched normal. The
sample inventory narrows that: 6 subjects (`Pt1609`, `Pt1706`, `Pt1723`,
`Pt1732`, `Pt1738`, `Pt1834`) carry only a `pre` sample and no normal, so 6 pre
WXS tumors have no matched normal; the remaining 52 pre + 42 on tumors are
covered by 64 normals. Sample naming:
`Pt####_{norm,pre,on}.R{1,2}.fastq.gz` for WXS and
`Pt####_{pre,on}_rna.R{1,2}.fastq.gz` for RNA. Filename quirk: `Pt1676`'s pre
WXS pair is named `Pt1676_pre2_R1/R2.fastq.gz` (there is no `pre_R1/R2`); it is
still exactly one pair for that sample. Every sample links to exactly 2 files.

### Download state (live)

| Item | Value |
|---|---|
| Verified files | **226 / 400** (1.125 TB of 1.96 TB = 57.5 %) |
| In flight | 5 partial files, mirror slice size 19.9 GiB |
| Failed (status `missing`) | `EGAF00008207626`, `EGAF00008207627`, `EGAF00008207628`, `EGAF00008207656` |
| Rate / ETA | 2–3 MiB/s, ~3 days remaining (as of 2026-10-22T12:38Z) |
| Free space | 1.2 PiB |

Source of truth: `EGAD00001011302/logs/progress-summary.json` and
`progress.log` (rewritten every minute). A cron/tmux monitor
(`monitor-check.sh`) resumes stalled sessions and refuses to restart when the
EGA auth endpoint is down.

Layout:

```
EGAD00001011302/
├── data/EGAF…/<original filename>         # 231 EGAF directories, 1.15 TB
├── state-EGAD00001011302/
│   ├── manifest.json                       # frozen 400-file inventory + MD5s
│   ├── progress.json                      # per-file verified/failed state
│   ├── benchmark.json                     # 1/4/8-connection pilot
│   └── metadata/{dataset,studies,samples,files,file_samples,runs,provenance}.json
├── logs/                                   # progress + guard + verify logs
└── private/ega-credentials.json
```

The downloader bundle (PyEGA3 5.2.0, locked Pixi env, verification ADR) is at
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/EGA-Neoantigen/`.

**No VCFs, no BAMs.** The dataset is usable only after download completes and
reads are aligned; there is no truth set in the EGA payload.

---

## 5. `SEQC2` — somatic benchmark (HCC1395)

FDA-led SEQC2 / MAQC-IV somatic reference: HCC1395 (tumor, ATCC CRL-2324)
vs HCC1395BL (normal, CRL-2325), GRCh38, BWA-MEM + Picard MarkDuplicates.

### Data forms on disk

| Assay | Center | Samples | Files / size |
|---|---|---|---|
| WGS | Illumina (`IL`), NovaSeq (`NS`), Fudan (`FD`) | 3 tumor/normal pairs | 6 BAM / 502 GB |
| WES (Agilent SureSelect v6+UTR) | Loma Linda (`LL`), Illumina (`IL`), Fudan (`FD`) | 3 pairs | 6 BAM / 38 GB |
| FFPE-WES 1 h fixation | Illumina (`IL`) | 1 pair | 2 BAM / 69 GB |
| FFPE-WGS 1 h fixation | Illumina (`IL`) | tumor (`FFG_IL_T_1h`) complete; normal only `.bai` | 1 BAM / 146 GB |
| Bulk poly(A) RNA | LLU, HCC1395 tumor only | 3 of the 5 manifest runs staged (SRR9134697, SRR9134699, SRR9134727; NextSeq 550, 75×2) | 6 FASTQ / 7 GB |
| Truth | SEQC2 v1.2.1 | sSNV 39,447 · sINDEL 1,625 | 4 files / 22 MB |

Root: `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/`
(`WGS/`, `WES/`, `FFX/`, `FFG/`, `RNA/`, `truth/`, `metadata/`).

### Truth and evaluation regions

- `truth/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz`
- `truth/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz`
- `truth/High-Confidence_Regions_v1.2.bed`
- `metadata/ComprehensiveCancer.dna_manifest.20220908.bed` — Twist Comprehensive
  Cancer panel BED used to subset BAMs for somatic benchmarking **not** the WES
  capture kit.

### Readiness

- FFG is incomplete: `FFG_IL_N_1h.bwa.dedup.bam` is absent (only its `.bai`),
  and `FFG_IL_T_1h.bwa.dedup.bam` still has a `.aria2` partial marker.
- RNA is tumor-only, so SEQC2 supports DNA-only benchmarking unless RNA is used
  as an orthogonal modality without a matched normal.
- Samplesheets exist for WES_LL, WES_IL, WGS_IL (`examples/seqc2/csv/`); pipeline
  outputs exist for those three (105 GB under `examples/seqc2/output/`), and
  comparison runs are recorded in `examples/seqc2/comparison/`.
- Hybrid (DNA BAM + RNA FASTQ) samplesheets: `examples/seqc2/hybrid/csv/`
  (`seqc2_wes_ll_hybrid.csv`, `seqc2_wgs_il_hybrid.csv`, `hg008_wgs_hybrid.csv`).

---

## 6. `HG008` — NIST somatic reference

NIST GIAB pancreatic ductal adenocarcinoma reference pair HG008-T (tumor) /
HG008-N-D (normal), GRCh38-GIABv3, used as the external truth benchmark.

### Data forms on disk

| Form | Detail | Files / size |
|---|---|---|
| WGS BAM — Illumina | tumor 161× and 195×; normal 118× and 169× | 4 BAM |
| WGS BAM — Element StdInsert | tumor 102×; normal 72× | 2 BAM |
| p21 tumor DNA FASTQ | 103× PCR-free NovaSeq X 2×150, two lanes (`BCM_ILMN-HG008Tp21_20250521`) | 4 files |
| p21 tumor RNA FASTQ | ribodepleted total RNA NovaSeq 6000 2×150, libraries IL23896 + IL23897 | 4 files |
| Reference | `GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz` (+`.fai`,`.gzi`) | 756 MB |

The six WGS BAMs total ~1.1 TB; the p21 DNA + RNA FASTQ tree is 181 GB
(`giab/data/hg008/`).

All six BAMs and all four p21 DNA/RNA FASTQs passed published MD5 verification
(`docs/hg008-verification-log.md`).

### Truth sets (`giab/data/giab_benchmarks/`)

| Set | Content | Records |
|---|---|---|
| `smvar_v0.3/` | HG008-T somatic SNV/indel draft benchmark, `tumornormal` / `somatic_tumornormal` / `tumorvariants` VCFs + HC-region BEDs | 20,692 somatic (`somatic_tumornormal`) |
| `stvar_cnv_v0.5/` | HG008-T somatic SV/CNV draft benchmark VCF + BEDPE/BED | 210 PASS |

### Readiness

- Benchmark-ready for DNA-only (`HG008-T` 161× vs `HG008-N-D` 118×) and for the
  DNA+RNA hybrid (`examples/seqc2/hybrid/csv/hg008_wgs_hybrid.csv` adds the two
  p21 RNA libraries as `RT`).
- p21 DNA/RNA are FASTQ only — there are **no p21 BAMs**; the p21 CRAM was
  deliberately not downloaded (unknown build).
- Truth VCFs are NIST draft benchmarks, not independently re-derived truth.
- Held for external benchmarking; never used to train the weak-label model
  (`/t9k/mnt/hdd/work/Vax/neo_soma/G0_DATASET_READINESS.md`).

---

## 7. `CASTLE` — long-read cancer cell-line panel

Multi-technology WGS of matched tumor/normal cell-line pairs, GRCh38, used as
an orthogonal-technology benchmark and as a long-read reference.

| Attribute | Value |
|---|---|
| Pairs | HCC1954, HCC1937 / HCC1937BL, Hs578T / Hs578Bst (breast); H1437, H2009 (lung) |
| Technologies | PacBio HiFi (pbmm2), Oxford Nanopore (minimap2), Illumina (bwa-mem2), plus Hi-C and Pore-C BAMs |
| Files | 182 BAM / 341 BAI / ~26 TB |
| Truth | no NIST truth VCF; `benchmarking/` holds DeepSomatic HCC1395-model and multicancer-model call sets + high-confidence-region BEDs |

Root: `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/castle/`.
Not used by any current pipeline run in this repo; listed for completeness
because it is the largest single dataset on disk (~26 TB).

---

## 8. `CRC` — colorectal cancer (not staged)

1,063 tumor/normal pairs from a Swedish population cohort (Nunes et al.,
*Nature* 633:137, 2024; PRJEB61514 / E-MTAB-12862). **Zero bytes of sequence
data are staged locally**; the only local artifact is an 820 KB analysis
metadata JSON in the `iseq_gc` downloader workspace.

| Data form | Access | Local |
|---|---|---|
| Raw WGS, ~300 TB (1,063 pairs) | restricted — U-CAN biobank, Swedish ethics + GDPR | no |
| Somatic SNV/CNV/SV calls (2,126 samples, 8,504 files) | public — EVA PRJEB61514 | no |
| RNA expression (1,063 T + 120 N) | public — ArrayExpress E-MTAB-12862 | no |

Not usable for a pipeline run without an external download; listed so it is not
mistaken for staged input. The 2,126 CRC metadata rows that an earlier summary
attributed to `iseq_gc` are these EVA sample records, not sequence data.

---

## 9. Cross-dataset matrix

What exists per dataset, by data form and VCF type:

| Dataset | raw FASTQ | aligned BAM | caller VCF | consensus/rescue VCF | truth VCF | parquet/labels |
|---|:--:|:--:|:--:|:--:|:--:|:--:|
| seq2neo | ✅ | ✅ DN/DT/RT | ✅ 6/sample | ✅ | — | ✅ |
| GC | ✅ partial | ✅ N/T BQSR | — | — | — | — |
| HCC | ✅ | ⚠ tumor only (77) | ⚠ vendor tumor-only (77) | ⚠ 13 patients | — | — |
| EGAD00001011302 | ⏳ 57.5 % | — | — | — | — | — |
| SEQC2 | ⚠ RNA only (3 runs) | ✅ 8 designs (7 complete) | ⚠ in repo outputs | ⚠ in repo outputs | ✅ | — |
| HG008 | ✅ p21 tumor only | ✅ 6 | — | — | ✅ | — |
| CASTLE | — | ✅ 5 pairs × 3 tech | — | — | ⚠ DeepSomatic call sets | — |

Entry points for this pipeline:

| Dataset | `--step mapping` (FASTQ) | `--step variant_calling` (BAM) |
|---|---|---|
| seq2neo | ✅ 688 files / 346 runs | ✅ 189 BAM |
| GC | 47 linked DN + DT + RT sets by metadata | 160 BQSR BAMs for DNA checks |
| HCC | ✅ 544 + 224 pairs | ❌ no normal BAM |
| EGAD00001011302 | ⏳ after download | ❌ |
| SEQC2 | ⚠ RNA only | ✅ paired BAM |
| HG008 | ✅ p21 tumor DNA/RNA | ✅ tumor+normal BAM |

Reference genome for every pipeline run above: GRCh38
(`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/references/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta`).
The HG008 truth VCFs were built against the frozen GIABv3 reference, so
HG008/CASTLE BAMs are used as-is and p21 FASTQ must be re-aligned to GIABv3.

---

## 10. Gaps and open items

1. **EGAD00001011302 is mid-download** (57.5 %). Four files are in `missing`
   state and need a retry after the current queue drains; five partials are
   still being assembled. Do not plan training on it before
   `state-EGAD00001011302/SUCCESS.json` exists.
2. **GC requires sequence identity checks.** Use the GSE122401 crosswalk and
   keep the training pilot separate from the reserved calibration and evaluation donors.
3. **HCC has no normal BAMs and only partial pipeline output** (13 of 109
   eligible patients). Vendor VCFs are tumor-only Mutect2 + panel of normals.
4. **SEQC2 FFG pair is incomplete** (normal BAM missing, tumor BAM still
   `.aria2`). Seven of eight designs are complete.
5. **seq2neo release approval is scope-limited** to the 58+5 split; the
   per-row `candidate_status`/`label_qc_verdict` columns are pre-approval
   history and must not be read as the current verdict.
6. **The repo copy of `output_three_class_v2_20260919/` lacks per-sample VCFs.**
   Consumers that need the label VCFs must read the shared root.
7. **CASTLE has no NIST truth VCF** — its `benchmarking/` tree holds DeepSomatic
   call sets and HC-region BEDs, which are not independent truth.
8. **CRC has no local data.** Raw WGS is access-restricted (~300 TB); only EVA
   somatic calls and ArrayExpress expression are public, and neither is staged.

---

## 11. Provenance and re-verification

| Check | Command |
|---|---|
| Rebuild the machine-readable attribute table for GC/HCC/giab/CRC metadata | `python3 /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/build_statistics.py` → `sequencing_statistics.tsv` (3,406 rows) |
| BAM reference build / sample names | `samtools view -H <bam> \| head` |
| VCF record counts | `bcftools view -H <vcf.gz> \| wc -l` |
| seq2neo release integrity | `sha256sum -c` against the pins in `examples/seq2neo/docs/TRAINING_DATA_GUIDE.md` §1 |
| seq2neo evidence sidecar | `python3 bin/verify_variant_evidence.py --output examples/seq2neo/info_v1_20260922` |
| SEQC2 truth / BAM checksums | `md5sum -c WGS.md5 WES.md5 FFX.md5` under `seqc2/metadata/` |
| HG008 checksums | `checksums_{nygc,bcm,element}.md5` in `giab/data/giab_bams/`, plus `urls/smvar_checksums.md5` for truth |
| EGAD download state | `cat EGAD00001011302/logs/progress-summary.json`; monitor tick `bash EGAD00001011302/monitor-check.sh full` |

Companion, narrower documents (do not duplicate them):

- `examples/seq2neo/docs/TRAINING_DATA_GUIDE.md` — how to load the approved release
- `examples/seq2neo/docs/COHORT63_INFO_INTEGRATION.md` — label/evidence reconciliation
- `docs/SEQC2_CONSENSUS_RESCUE_FINAL_REPORT.md` — SEQC2 benchmark interpretation
- `docs/RECONSENSUS_RERUN.md` — regenerating labels from caller VCFs
- `docs/EVOSOMATIC_CASTLE_DATASET_SETTINGS.md` — CASTLE demo/formal candidate settings, DeepSomatic/Seq2Neo rules, Phase-1 v2 bounded development sample/resource bound and pending formal feature status
- `docs/EVOSOMATIC_SEQ2NEO_LABEL_REFINEMENT.md` — Seq2Neo label audit (INDEL/RNA), independent verification, primary-only v5 candidate package, Phase-1 v2 modality contract/extraction receipts and mixed-model benchmark/stratification plan
- `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/sequencing_statistics.md` — TSV companion for the GC/HCC/giab/CRC metadata trees
