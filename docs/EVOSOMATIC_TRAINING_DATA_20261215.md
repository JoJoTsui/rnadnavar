# EvoSomatic training data decision, 15 December 2026

For current inputs see the [CASTLE inventory](EVOSOMATIC_FORMAL_INPUTS.md#castle)
and [Seq2Neo v3 decision](EVOSOMATIC_FORMAL_INPUTS.md#seq2neo).

On 15 December we kept the Seq2Neo `somatic` incumbent and planned to compare
genome-wide CASTLE SNVs and INDELs with the same lines restricted to capture.
GC remained unlabeled. At the time no cohort addition had demonstrated a gain.

## Public inputs prepared before model selection

**Use the v3 manifest for read paths.** The older v1 and v2 records point to three damaged shared tumor BAMs. Full-file MD5 failed on the 100× Illumina downsampled H1437, HCC1937 and H2009 tumor files despite correct file sizes and index hashes. The originals remain unchanged. Do not load BAMs from the older manifests or a directory glob.

The block scan identified eight damaged ranges. Separate copies with those ranges restored from the generation-pinned Google objects matched the publisher MD5s. The package retains the public range bytes and provenance in `recovered/`. HCC1954 tumor, all four normals and all eight Illumina BAM indexes passed without repair. Historical review results below describe earlier inputs and do not replace the v3 verification.

Use `training/public-prep-v3/INDEX.json` under the
[dataset catalog](EVOSOMATIC_FORMAL_INPUTS.md#find-the-files). The package uses only anonymously available sources. Existing public reads are linked by absolute path. Keep the package on the shared host. No account, restricted download or model training was used. The public assembly file is [GRCh38 no-alt](https://storage.googleapis.com/deepvariant/case-study-testdata/GCA_000001405.15_GRCh38_no_alt_analysis_set.fa.gz), accession GCA_000001405.15. The uncompressed sequence file SHA-256 is `9cce8b926416dd96b152deea85188495b75f7ac8d634cc723a017067be8702b7`.

### Training inputs

The 280-entry `SHA256SUMS` manifest has SHA-256 `81bc62d4a5983f10821f79f06f82b34d88dfefc51eaa40d697846b8bddfbe6a6`. Run `sha256sum --strict -c SHA256SUMS` inside the package for the local artifacts. Large BAMs have separate MD5 entries in the dataset manifests. The persistent recovered BAMs matched all 19,454 SHA-256 chunks of the MD5-verified copies. Replaying the read checks from the corrected paths reproduced all fingerprint tables and review windows byte for byte. The final indexed recount passed for all eight CASTLE tables, eleven benchmark views and the review panel.

Use `castle/dataset.json` and only the line-specific files it names. The four development lines use the [CASTLE panel](https://github.com/CASTLE-Panel/castle). One GRCh38 tabix table per line and territory contains contig, start, end, REF, ALT and provisional class. Coordinates are zero-based, half-open. The `genome` view covers chr2–20 and already contains the `capture` subset. No labels came from SEQC2 or HG008 records. Upstream model exposure remains possible.

* All 16 per-line, per-territory and per-class comparisons matched the screened v2 source rows after reference validation and normalization. See `validation.txt`. Use the four-line counts below. Germline labels do not establish a Reference class.
* All eight Illumina BAMs use the same sample name. Join on the manifest line and role. In 19 seeded 100 kb windows on chr2–20 chosen with seed 31215, tumor ALT fractions correlated most strongly with the assigned normal for every line. Matched correlations ranged from 0.772 to 0.895. The highest cross-line correlation was 0.217. The fingerprint used at least 2,939 sites per comparison, MAPQ and base quality ≥20 and REF plus ALT depth ≥10 in both libraries. See `castle/identity.json`.
* The separate `review/` directory is excluded from training labels. It contains 3,684 SNV and 24 INDEL nominations, including 710 in capture regions. These came from 4,700 candidates across one 50 kb window per training chromosome per line. Seed 1215 chose the same windows for each line among bins containing 5–25 kb of target sequence. This deliberately enriches for capture intervals.
* Review rows require ≥2 distinct Illumina tumor query names supporting one ALT, no competing ALT with ≥2 names, confidence-mask containment and a 50 bp exclusion around recorded variants. Illumina normal and HiFi tumor and normal each require ≥12 informative names, ≥90% REF at the anchor and zero matching ALT. The screen uses MAPQ and anchor base quality ≥20. Low-frequency real variants and nearby INDELs can pass. HiFi files were checked for readability and indexed access. Their full digests were not recalculated.
* `review/<line>.tsv.gz` contains contig, start, end, REF, ALT, capture flag, Illumina tumor depth and ALT count, followed by depth, REF and ALT counts for each of Illumina normal, HiFi tumor and HiFi normal. No review row overlaps a prepared training label for that line. Keep the windows with the development donors.

### Benchmark inputs

[NIST HG008 draft v0.4](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/analysis/NIST_HG008-T_somatic-smvar_DraftBenchmark_V0.4-20261006/) adds a benchmark version for the existing donor. All nine GRCh38 files passed publisher MD5 checks. Use the recommended single-sample tumor VCF with the matching `all` BED or the optional `nogermlineinterference` mask. The original v0.3 benchmark remains unchanged. [SEQC2 v1.2.1](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1/) uses both publisher PASS tiers and v1.2 confidence regions. Pair each derived VCF with its own BED. Counts are ALT alleles with the full REF span inside the region.

| Public benchmark | Region | Callable bases | SNVs | INDELs |
|---|---|---:|---:|---:|
| SEQC2 | WGS | 2,485,467,324 | 39,447 | 1,566 |
| SEQC2 | WGS restricted to capture | 80,711,709 | 1,159 | 41 |
| SEQC2 | WES_LL scoring | 79,850,333 | 1,149 | 41 |
| HG008 v0.4 all | WGS | 2,792,558,347 | 9,342 | 8,659 |
| HG008 v0.4 all | Capture | 86,063,739 | 198 | 49 |
| HG008 v0.4 all | chr20 | 59,857,766 | 216 | 130 |
| HG008 v0.4 all | chr20 capture | 2,277,296 | 3 | 1 |

The SEQC2 publisher INDEL file has 1,625 entries. Full-span containment removes 59 from the genome-wide scoring view. Keep the historical WES_LL scoring mask distinct from the raw WGS capture intersection. The eight HG008 views, including the four alternative masks, are in `hg008/benchmark.json`. Their BEDs and VCFs were independently reproduced with bedtools and bcftools. Scores from earlier releases cannot be transferred to new denominators.

The six CSVs in `seqc2/` and `hg008/` use the existing hybrid sample-sheet columns. They pair WES_LL, WGS_IL and HG008 BCM 195×/169× DNA with optional tumor RNA. Three SEQC2 runs and two HG008 libraries are technical inputs to two benchmark lineages. The HG008 RNA is passage 21. The older BCM benchmark DNA has different provenance. Use `hg008/p21_dna.json` for the two same-passage tumor DNA FASTQ lanes when needed. The CSVs do not claim same-passage matching. Benchmark BAMs and p21 DNA rely on existing MD5 receipts and size checks. BAMs also passed indexed read checks. The ten RNA FASTQ MD5s were recomputed. RNA remains in FASTQ form. Measure RNA depth after alignment before defining RNA-covered evaluation subsets.

## WGS decision and SNV errors

The last directly comparable results come from round 21 and the capture verification at `b9b30f33`. Herdr showed follow-up INDEL experiments in progress through `eefa2f49`. The package below records the input hashes and subtraction in `audit.txt`. Capture means genomic targets, not observed RNA depth.

| HG008 chr20 SNVs | Capture TP/FP/FN | Remaining TP/FP/FN | FP/Mb inside | FP/Mb outside |
|---|---|---|---:|---:|
| somatic | 3/2/0 | 217/117/4 | 0.879 | 2.011 |
| all_three | 3/2/0 | 217/131/4 | 0.879 | 2.252 |
| DeepSomatic | 3/0/0 | 217/6/4 | 0 | 0.103 |

Subtracting the 2,276,348 capture bases from 60,442,768 callable bases leaves 58,166,420. For all_three, 125 of 127 excess false calls occur outside capture, which covers 96.2% of callable territory. Only two false calls inform the within-capture rate. This supports testing WGS exposure but cannot isolate training coverage from depth, protocol, donor or mapping effects. On SEQC2 WES_LL the same model misses 368 SNVs versus 213 for DeepSomatic and produces 73 versus 21 false calls. Investigate candidate recall and classification separately even inside capture.

## Genome-wide package and negative labels

`.artifacts/castle-wgs-v2/` extends the local v1 package described below. Verify with `sha256sum --strict -c SHA256SUMS` from that directory. The 66-entry manifest has SHA-256 `b9356cc2075a3ce9a1d8ef7186a772a9fdab0be2b343bd99ac69c1e959a3e0c6`. The ignored folder depends on the local v1 inputs. The existing BAM paths remain read-only. No trained checkpoint is included.

The [publisher inventory](https://storage.googleapis.com/storage/v1/b/brain-genomics-public/o?prefix=publications/park2024_deepsomatic/benchmarking/DeepSomatic_multicancer-model_benchmark/) lists full multicancer VCFs for four eligible lines. I downloaded their VCFs, indexes and masks and checked all 12 sizes and MD5s against `full.json`. These files contain 21,093,017 GERMLINE and 346,157 PASS records across all contigs. RefCall, LowQual and NoCall appear in the header but have zero records. GERMLINE provides provisional non-somatic examples. PASS from this extra source alone does not establish somatic truth.

`prepare.sh` restricts chr2–20 to the intersection of three confidence masks. It removes agreement positives overlapping full-VCF germline spans and excludes germline candidates overlapping any non-germline record from the three VCFs. It uses full REF containment and exact allele representations. Exclude ambiguous nearby haplotypes after normalization before fitting. Hs578 lacks this full VCF in the release. Keep its positives separate from the matched comparison.

| Four-line pool | Provisional somatic SNVs | Provisional somatic INDELs | Germline SNVs | Germline INDELs |
|---|---:|---:|---:|---:|
| C, capture | 4,282 | 155 | 241,588 | 27,693 |
| D, all chr2–20 including capture | 212,269 | 7,978 | 11,387,419 | 1,776,395 |

Use `*.screened.bed` and `*.germline.bed.gz` for D and their `.capture.gz` subsets for C. Each has five fields in the v1 coordinate convention. Do not concatenate C and D. The intermediate `*.positive.bed` files precede conflict screening. `verify.sh` tested allele shape, compressed germline integrity and zero germline overlap with v1 positive spans per donor. `counts.txt` lists donor counts.

`spotcheck.py` sampled 12 chr2 SNVs per line per class with seed 1215. In matched normal BAMs, all 48 germline sites had at least two ALT query names and all 48 screened somatic sites had zero. Minimum observed depths were 19 and 28 respectively. Counts use primary nonduplicate QC-passing reads with mapping and base qualities ≥20. This checks class orientation on a small slice. The normal is part of the evidence and cannot establish independent accuracy.

### Label policy across cohorts

* Keep three classes, Reference, Germline and Somatic, plus an excluded unknown state. Join candidates on donor, build and normalized allele. Mask low-callability, conflicts and unresolved representations. A missing VCF record alone never supplies a Reference label.
* CASTLE needs a separate artifact pool. Run the same candidate generator on the paired BAMs as for Seq2Neo. Inside callable masks, require independent high-depth reference evidence in tumor and normal across technologies and exclude uncertain loci and alternate haplotypes. Review low-depth, unpaired ALT and normal-ALT strata separately. Leave unconfirmed candidates unknown. Until those controls exist, use CASTLE for an auxiliary somatic-versus-germline loss and retain the Seq2Neo three-class loss. Do not treat millions of germline rows as sequencing errors.
* Keep Seq2Neo adjudicated Reference and Germline distinct. Unlabeled GC, HCC and EGAD00001011302 cannot contribute supervised negatives. For SMaHT, use its existing nonvariant control BEDs separately from parental germline controls, remove culture exclusions and respect mixture detection limits. SEQC2 and HG008 callable regions define evaluation denominators only.

### External acquisition checks

[LinST](https://pmc.ncbi.nlm.nih.gov/articles/PMC7722876/) supplies matched BAMs, small-variant truth and intervals. The [Terra workspace](https://app.terra.bio/#workspaces/broad-dsp-spec-ops-fc/somatic_truth_data_from_cell_lineage) returned HTTP 401 anonymously. [Lancet2](https://academic.oup.com/nargab/article/8/2/lqag036/8625920) has two-technology truth, but ENA marked all six corresponding NYGC short-read experiments SRX6743552/54/56/58/60/62 protected. The public [PRJEB27698 release](https://zenodo.org/records/3988185) supplies structural-variant truth. Do not substitute that for SNV truth or pair other passages without evidence. [DREAM](https://pmc.ncbi.nlm.nih.gov/articles/PMC6219177/) truth requests for syn2354306, syn2399959 and syn2485207 returned HTTP 403. No partial external cohorts were downloaded.

## Evidence from the model workspace

Herdr workspace EvoSomatic_Pileup, tab feat_fork, pane wF:pH. The experiment record is `docs/model/2026-12-14-seq2neo.md` at EvoSomatic commit `1d68e608`, rounds 20 and 21. Round 21 manifest SHA-256 is `94dc8d3299c30f8591dea5fdd251fd824d6725494db214c40b925634dc22eddd`.

| F1 by scope | somatic | all_three |
|---|---:|---:|
| Supported donor folds, SNV | .85033 | .85382 |
| Supported donor folds, INDEL | .89489 | .90453 |
| Supported validation, SNV | .90541 | .89796 |
| SEQC2 WES_LL, SNV | .771 | .780 |
| SEQC2 WES_LL, INDEL | .414 | .567 |
| HG008 chr20, SNV | .782 | .763 |
| HG008 chr20, INDEL | .706 | .762 |

Each seed recovered 67 versus 66 of 75 supported validation SNVs with six false positives each. Two validation INDELs cannot resolve the tradeoff. The combined model found 19 of 41 SEQC2 INDELs with seven false positives. Six of the 41 were unavailable to the classifier. Count nomination misses separately from scoring misses. HG008 chr20 SNV precision fell from .649 to .623 at .982 recall. Round 20 reduced recall from .226 to .047 on 357 positives with both matched and other-normal ALT evidence. Review that stratum separately before changing weights.

The additional capture comparison in `EvoSomatic_Pileup/results/breakpoint-20261213.Jg2ERA/wes-hc.obGHj9/{somatic,all_three}.wes.json` uses unpadded Agilent v6 + UTR targets. SEQC2 already intersects them with the confidence mask and permitted territory. On HG008 chr20 intersected with capture and confidence, both models called three true SNVs, two false SNVs and the only true INDEL with no false INDEL. Retain the broader chr20 analysis. Repeated evaluation makes both public datasets exploratory.

## Search for additional reference data

* [NIST](https://www.nist.gov/programs-projects/cancer-genome-bottle) describes HG009 sequencing. I could not verify a matching independent small-variant truth VCF and confidence BED for it. Later HG008 releases remain the same donor.
* [SMaHT COLO829BLT50](https://pmc.ncbi.nlm.nih.gov/articles/PMC12632906/) has real positive and control resources for an ultra-low-fraction mixture. The sibling `data/giab/data/smaht/colo829blt50/` already has truth, exclusions, full mixture RNA and targeted DNA. EvoSomatic commits `bef3a30f` and `2c2dc4dc` document prior transfer work. Keep it as a low-frequency stress panel. Targeted ascertainment cannot establish genome-wide precision.
* [NYGC](https://github.com/nygenome/3-cancer-cell-lines-on-2-sequencers) publishes calls for COLO829, HCC1143 and HCC1187. I could not verify small-variant callable masks and matching unrestricted assays from that release. CNV intervals cannot define SNV negatives.
* [CASTLE](https://github.com/CASTLE-Panel/castle) and [DeepSomatic](https://www.nature.com/articles/s41587-025-02839-x) provide paired WGS, model-derived benchmark calls and callable regions. CASTLE also lists tumor Kinnex Iso-Seq for these five lines. Keep that platform separate from the Seq2Neo short-read RNA arm. Excluding HCC1395 and HG008 from the downloaded data does not rule out upstream model exposure.

## Local CASTLE package

The 66-file manifest `SHA256SUMS` has SHA-256 `44a8811cbc2012f74502dc50607ab896089a20c2df5eb238dcf20dbddd512d85`. This package is local to the checkout. The table below is sufficient to compare the candidate pools without access to the BAMs.

The ignored folder `.artifacts/castle-training-v1/` contains GRCh38 inputs and reproducible selection scripts. Run `sha256sum --strict -c SHA256SUMS` there. The [publisher bucket](https://console.cloud.google.com/storage/browser/brain-genomics-public/publications/park2024_deepsomatic/benchmarking) supplied missing objects. Each line has an orthogonal-tools VCF and a PacBio+ONT multicancer VCF, each with index and matching BED. All 30 objects passed publisher MD5 checks. See `sources.json` for object generations and SHA-256. The two methods share evidence. Treat agreement as provisional positive evidence only.

`acquire.sh` stages the files. `agreement.sh` uses bcftools 1.25 and bedtools 2.31.1. It intersects the two confidence masks and retains exact biallelic PASS ACGT matches with the whole REF span inside the intersection. Equivalent representations can be missed. The headerless `*.agreed.tsv` files contain contig, zero-based start, exclusive end, REF and ALT. Only `*.wes.tsv` applies chr2–20 and full containment within the unpadded targets, SHA-256 `5c1ef78a805098d47979eaced87958b9b22d73eef81d6e1cab4d73231029e6e0`.

| Line | Capture SNV | Capture INDEL | Length change ≥10 bp |
|---|---:|---:|---:|
| H1437 | 1345 | 73 | 7 |
| H2009 | 2261 | 56 | 4 |
| HCC1937 | 348 | 13 | 7 |
| HCC1954 | 331 | 27 | 1 |
| Hs578 | 182 | 5 | 0 |
| Total | 4467 | 174 | 19 |

Across chr2–20 before capture restriction there are 9,162 agreed INDELs, 743 with length change ≥10 bp. Length alone misses shorter events with clipped ALT evidence. The table measures available examples, not sensitivity. H1437 and H2009 contribute 129 of 174 capture INDELs.

### Read support

Run `../../.venv/bin/python support.py` in the package with pysam 0.24.0. The `*.support.tsv` files append tumor depth, tumor ALT, normal depth and normal ALT as distinct query names at the anchor. Require MAPQ ≥20, primary nonduplicate QC-passing reads, no base quality cutoff and the exact anchored insertion sequence or deletion length. This is a screening count without local realignment. All 174 had ≥2 tumor ALT templates and ≥10 normal templates. Of these, 138 had zero normal ALT, including 16 long events. The remaining 36 had some normal support, 33 from H1437. Keep both strata for review. Do not infer germline status from one normal read.

`alignments.json` links four independent line pairs at nominal 100× tumor and 50× normal and Hs578 at 90× and 30×. All ten file sizes and BAI MD5s matched publisher metadata in `bam-source.json` despite older index timestamps. Full BAM checksums were not recomputed. The parent inventory records historical MD5 mismatches on five different full-depth BAMs. Avoid substituting those paths. Verify complete BAMs and reference identity before fitting. No model was trained in this audit.

## Experiment order

1. Preserve the [v4.1 roles](EVOSOMATIC_V41.md). Rebuild supplementary examples on the same 29 training donors using explicit tumor columns and correct block starts. Compare with archived extraction using identical primary rows, sampling, seeds and model. [The GC audit](EVOSOMATIC_GC_PILOT.md) found only five displaced final supplementary Reference sites in the audited donor. Measure the effect before attributing errors to it. Keep all 93,057 GC nominations and unverified HCC calls out of supervised labels.
2. Use five donor folds within training. Audit disputed germline and recurrent normal calls with independent evidence. Select hard negatives only from adjudicated negatives in each fitting fold. Keep ambiguous calls unknown. Match depth, allele fraction and repeat context across arms. Track candidate recall and classification precision separately by donor, length, clipping and RNA depth.
3. Compare corrected Seq2Neo alone, plus capture CASTLE C, then plus genome-wide CASTLE D. Both include SNVs and INDELs. Match per-line and per-class draws, steps, seeds and depth strata between C and D. Keep each lineage and its derivatives together in leave-one-line-out checks. Compare a second D run with more unique examples at fixed steps to separate diversity from territory. Keep the negative policy identical. Select on internal donor folds, including out-of-capture transfer, before inspecting external results.
4. For each arm compare DNA alone and DNA plus RNA on identical candidates. Define a covered Seq2Neo subset before fitting using tumor RNA depth ≥10 as a proposed starting value, independent of RNA ALT. Compare with all eligible rows and report uncovered performance. Mask absent RNA explicitly and randomly hide RNA on paired training rows. Keep DNA-only CASTLE rows out of RNA-specific losses.
5. Use paired donor differences across fixed seeds, report macro and pooled precision, recall, F1 and counts. Require reproducible INDEL gains without loss of supported validation SNV F1 or a rise in false positives on the same validation rows. Retain the incumbent if inconclusive. Keep the seven validation donors on chr21–22, two historical chr1 donors label-withheld and 13 confirmation groups sealed. Do not claim a labeled historical test score. Freeze thresholds before rerunning both modalities on SEQC2 and HG008 under the [pinned masks and truth versions](EVOSOMATIC_V41.md). Report RNA coverage strata alongside full denominators.

Current dataset status for the restored Seq2Neo source inputs, CASTLE settings and supplementary QC findings is recorded in [EVOSOMATIC_DATASET_STATUS.md](EVOSOMATIC_DATASET_STATUS.md); detailed CASTLE settings are in [EVOSOMATIC_CASTLE_DATASET_SETTINGS.md](EVOSOMATIC_CASTLE_DATASET_SETTINGS.md).
