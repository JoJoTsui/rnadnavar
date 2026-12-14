# EvoSomatic v4.1 dataset and donor comparison

RNA-V4-SPLIT-1212 and RNA-V4-BIAS-1212 · GRCh38 · 2026-12-12

This is a private retrospective development dataset. Read `INDEX.json` and `dataset.json` at the release root. Authenticate `SHA256SUMS` against the independently reported release digest and run `sha256sum --strict --quiet -c SHA256SUMS` there on a CPU worker before use. A missing file, NUL-filled metadata or changed hash invalidates the copy. Never train from a directory glob.

## Using the release

The [4060 sensitivity checks](EVOSOMATIC_GC_PILOT.md#historical-sensitivity-checks)
found a normal-first caller column and a skipped pileup position per block in
the historical supplement. Treat this release as a frozen baseline. A corrected
comparison requires the same changes on both training arms.

| Role | Donors | Chromosomes | Rows | Somatic SNVs | Somatic indels |
|---|---:|---|---:|---:|---:|
| Train core | 4 | 2–20 | 1,479,684 | 1,106 | 33 |
| Train pilot including core | 12 | 2–20 | 3,234,981 | 2,958 | 139 |
| Train all including pilot | 29 | 2–20 | 6,255,193 | 8,741 | 376 |
| Common validation | 7 | 21–22 | 91,790 | 83 | 2 |
| Historical test | 2 | 1 | 12,432,909 | withheld | withheld |
| SEQC2 WES_LL | 1 lineage | 1–22 | 320,420 | separate truth | separate truth |
| HG008 BCM | 1 lineage | 20 | 8,915,803 | separate truth | separate truth |

Only `train.receipts` is eligible for fitting. The first three rows are nested. Each role's receipt list contains SHA-256 and a path relative to the release. Each receipt binds the assay and reference hashes, candidate domain, counts and per-chromosome NPZ hashes. Load NPZ with `allow_pickle=False`. The `sites`, `tumor`, `normal` and optional `rna` arrays share row order. Use the pinned EvoSomatic `contrast_data.parts` reader and `contrast_extract.NAMES` feature order. Only training and validation parts have `label` (0 Reference, 1 Germline, 2 Somatic). Validation is for development ranking only. The historical test and public features have no labels. Truth is physically separate under `benchmarks/`.

## Reproducible methods

1. Freeze the five rnadnavar subset lists (63, 51, 44, 12, 6), the 58 historical role assignments, upstream pool, review verdicts, release manifest and structural report. Require the pinned 13-group reservation and calibration HOLD. Hashes and every inclusion or exclusion decision are in `selection.json`. The lists overlap and cannot be added.
2. Collapse the six source aliases in `group_fill_map.tsv` plus PRJNA298376_3812 into PRJNA298330_3812 as documented in the subset README. PRJNA298310_3812 is a different donor. The 4069/4096 pair crosses number suffixes. The resulting 56 groups comprise 31 training, seven validation, eight test, five mixed-history and five legacy groups. Exclude mixed histories, legacy reserves and two representatives without PASS. Never promote an alias, a historical test or an archived-six exposure to new evaluation.
3. Within each tier sort full sample identifiers lexicographically. The four eligible training representatives in the 12 list form the core. Append the three additional eligible training representatives in the archived six, then the first five unused eligible training representatives in the 44 list. Append remaining eligible training representatives from the 51. For validation take the two eligible members of the 12, then two more from the 51, then the remaining three. Use only the two historical test donors already in the 12. Exclude the other five eligible tests from this experiment. Check membership against the pilot before expansion.
4. Cross-check matched normal DNA, tumor DNA and tumor RNA assignment against the handoff and DNA maps. Require unique assay digests. Compare tumor DNA and RNA ALT fractions to the assigned normal and every other development normal on a fixed 10,850-site chr2 fingerprint panel. Require ref + alt depth at least 10 in DNA or 5 in RNA, and at least nine times the other-allele count. Use at least 50 mutually callable sites per comparison, assigned Pearson correlation ≥0.5 and margin ≥0.1 over each alternative. Quarantine the entire donor on either failure. One proposed training donor (4203) had only two callable RNA sites and zero minimum shared sites. Keep the prior screen, repeat the check on accepted donors and verify cross-role identities. Do not backfill failures. The 13 reserved groups remain sealed.
5. Restrict training to chr2–20, validation to chr21–22 and historical tests to chr1. Donor separation controls patient and assay reuse. Chromosome separation also limits repeated loci. The design estimates a joint donor and chromosome shift. A within-donor chromosome experiment would measure transfer to new loci in already observed patients. The current design cannot isolate the two shifts.
6. Preserve reviewed labels and the frozen supplementary G3, G4, G5 and G7/F2 decisions. For supervised features keep ACGT substitutions and simple anchored insertions/deletions. Exclude 9,811 Reference and 15 Germline training rows, and 55 Reference and one Germline validation row, for unsupported representation. Zero Somatic rows were lost. The full training arm has 5,238,059 Reference, 1,008,017 Germline and 9,117 Somatic rows. These are weak labels. Discovery instead enumerates tumor DNA observations upstream of scoring on the requested territory, with mapping and base/event quality at least 10, two observations of the same SNV ALT or one eligible indel event. Two read observations need not be two templates. The large historical test count reflects a different nomination process.

### Fixed-budget comparison

Use EvoSomatic_Pileup `60658a8941dd180d3b8a5dcaf027c68a02d4f199` and native extractor SHA-256 `8c43dd03a936ad9065f69b17ece4885ffdb8db90b2f665f37abad88b5803630f`. The adapter pins the six development modules and checks every active part and label count. It fits each arm from scratch using seed 1212, 384 DNA updates followed by 192 RNA updates on covered rows with DNA frozen. Batch size is 768, with equal class mass and equal donor mass within each class. Within a donor and class use the archived weights (Reference ALT1 ×5, ALT2+ ×25, weak normal Germline ×4). AdamW uses learning rate 0.003 and weight decay 0.02. Analyze paired DNA and DNA+RNA CPU scores by average precision (AP) at the end of ties, with one validation donor omitted in turn for sensitivity. No fitted cutoff, model selection by test outcome or calibration. The same seven validation donors are reused. These diagnostics do not estimate unseen deployment accuracy. The single allocation and seed confound donor composition with size.

### Bias and expansion

G7 removes supplementary Reference sites with at least two ALT fragments. In the accepted training chromosome mask, 221,558 of 409,864 supplementary Reference rows were removed. The two extra 4060 false positives were primary review Reference. On chr19 bases 1–5,000,000 in the 12 training donors, 1,638 rows were removed and 60 met the discovery screen. Nine had normal ALT support. All 60 had at least one older source index. Zero have independent adjudication. The audit summary points to an external private review queue deliberately omitted from the release. Existing observations, reprocessing, aliases and model errors cannot supply a separate assay. Require independently prepared tumor and matched normal DNA, linked specimens and allele-specific independent training-only review with explicit stratum and uncertainty. Review complex alleles as haplotypes. Follow `docs/V4_HARD_NEGATIVES.md`. Never train on a benchmark, an evaluation label or an unresolved site.

The local hepatocellular carcinoma inventory describes 109 complete in-house sample sets with vendor identifiers and no verified public accession. The summary digest is `f587aa64b5a3bc39d58fde329b2f853b636c0efc058782ac70fc9b41a041f31f`. See `docs/DATASET_INVENTORY.md` sections 2–4. EGAD00001011302 is controlled. A [BioProject accession](https://www.ncbi.nlm.nih.gov/bioproject/298376) identifies a study and its linked [dbGaP access conditions](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001003.v1.p1) still matter.

The release contains no gastric expansion donors. The subsequent [two-donor GC pilot](EVOSOMATIC_GC_PILOT.md#verified-review-package) has a separate review package. Both donors passed identity checks. All 93,057 supplementary nominations remain unlabeled. Keep the v4.1 training, validation and historical test roles fixed.

### Observed development results

The A40 run (PyTorch 2.5.1+cu124) used 90,198 validation SNVs with 83 positives. `development/study.json` binds each checkpoint and score file. `development/stability.json` records an independent AP calculation on exactly the same rows. Values below are rounded.

| Train donors | DNA AP | DNA + RNA AP | Paired change with RNA |
|---:|---:|---:|---:|
| 4 | 0.8385 | 0.8221 | −0.0164 |
| 12 | 0.8457 | 0.8535 | +0.0078 |
| 29 | 0.8767 | 0.8727 | −0.0040 |

The 29-minus-12 change stayed positive under all seven single-donor deletions. Ranges were +0.0161 to +0.0463 for DNA and +0.0084 to +0.0343 with RNA. These sensitivity ranges have no confidence-level interpretation. For 29 donors the RNA change ranged from −0.0096 to −0.0019. Favor the 29-donor DNA arm for further development and retain RNA as an experiment. Two validation somatic indels are insufficient for a defensible threshold. Require independently reviewed calibration donors before locking a caller. Freeze the benchmark protocol and keep the 13 confirmation groups untouched until independently authorized.

## Public benchmarks and limitations

Check `benchmarks/sources.json`, `benchmarks/truth.json`, `benchmarks/HG008/chr20/views.json` and the original release READMEs in `benchmarks/publisher/`. All masks use 0-based half-open BED coordinates. Include the full original VCF REF span before normalization. These counts describe input truth, without considering model predictions. Retain all eligible truth alleles in recall denominators, including undiscovered alleles. Freeze the query, software, checkpoints, cutoffs and haplotype-aware matching before comparison. Document representation failures, complex or unassessable events, and sensitivity analyses separately. Avoid treating unassessed territory as negative. Report each lineage, modality and version separately. Neither public lineage provides new independent confirmation after development exposure.

### SEQC2 HCC1395 and HCC1395BL

Use `benchmarks/SEQC2/inputs/`. The Agilent SureSelect Human All Exon v6 + UTR capture is lifted to GATK GRCh38. Intersect autosomal targets with the publisher v1.2 confidence BED and permitted calling regions. Calling uses 128 bp target padding and excludes protected regions with 10 kb context. The audit rebuilt the mask from source intervals, matched all 268,573 scoring intervals (79,850,333 bases) and reproduced both sets of prepared sites and truth alleles. Calling includes extra contigs outside scoring. Do not score the full calling BED.

* Primary pair — `truth/full-wes.publisher_pass.truth.vcf.gz` and `territory/scoring.bed`. [SEQC2 v1.2.1](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1/README.md) corrects the earlier callable-region inconsistency. PASS includes 1,115 HighConf and 75 MedConf alleles (1,149 SNVs and 41 indels).
* Sensitivity — `truth/full-wes.highconf.truth.vcf.gz` with the same BED (1,077 SNVs and 38 indels). Explicitly report how omitted MedConf alleles are handled. Prepared 0/1 genotypes are synthetic comparison placeholders. Original VCFs preserve confidence tags.
* Publisher LL DNA BAM and index MD5s were verified. Picard ReorderSam omitted the HCV-1 and HCV-2 decoys from the target dictionary. The unplaced totals increased by exactly 72 tumor and 95 normal records. Every retained contig's mapped and unmapped counts agreed. Publisher DNA BQSR remains unverified. The RNA CRAM is matched at cell-line level. Same-aliquot identity is uncertain and 6,904,940 scoring bases are outside the RNA BQSR interval set. Report RNA coverage strata without shrinking the primary denominator. WGS_IL is another measurement of the same lineage. Disclose HCC1395 exposure for comparison models.

### GIAB HG008

Use `benchmarks/HG008/` with BCM Illumina tumor 195× and duodenal normal 169× on GRCh38-GIABv3. Both full BAMs and indexes match publisher MD5s. Ordered decoded chr20 records match the extracts including tags and qualities (97,390,623 mapped tumor and 78,479,369 mapped normal). The source normal index timestamp is older than its alignment. The two chr20 sequences in GATK and GIABv3 agree. Keep each complete reference with its own data. This is DNA only. An RNA FASTQ from another preparation does not establish a matched RNA benchmark.

Use the files sharing each stem in `benchmarks/HG008/chr20/` (`.bed`, `.vcf.gz`, `.vcf.gz.tbi`). The [v0.3 draft](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/analysis/NIST_HG008-T_somatic-smvar_DraftBenchmark_V0.3-20260425/README.md) and [v0.4 draft](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/analysis/NIST_HG008-T_somatic-smvar_DraftBenchmark_V0.4-20261006/README.md) target clonal small variants. These files use the single-sample tumorvariants VCF. Preserve missing FILTER (`.`), phasing and ALT order. The paired somatic_tumornormal VCF is provided as provenance. Keep normal-relative genotype handling explicit. This benchmark cannot establish low-VAF subclonal sensitivity.

| Stem | Scope | Bases | SNV ALT | Other ALT |
|---|---|---:|---:|---:|
| v0.3.nogermlineinterference | Historical primary | 60,442,768 | 224 | 76 |
| v0.3.all | Historical sensitivity | 60,449,900 | 228 | 142 |
| v0.4.all | Updated primary | 59,857,766 | 216 | 130 |
| v0.4.nogermlineinterference | Updated sensitivity | 59,851,032 | 213 | 68 |

Count ALT alleles before normalization. Other includes all non-SNV representations. Genome-wide each version has 19 multiallelic records. v0.3 has 18,946 records, v0.4 has 18,871. An independent bedtools subtraction found 46 v0.3 intervals (4,046 bp) in nogermlineinterference outside all. On chr20, [29093802, 29093971) adds 169 bp with zero truth alleles. This affects eligible false-positive territory. Keep the two original masks intact. The corresponding v0.4 difference is zero. Never switch masks or versions based on performance.

## Regeneration and compute

Use the original rnadnavar checkout. The command examples point to the December snapshot. Choose a new private working directory per replay. Run only the small metadata step on the login host. Read the local T9K launcher instructions and use the shared project mounts. The launcher checks admission before submission. Check the job terminal phase, exit status, private job logs and output hashes before each dependent step. GPU runs also record utilization in `jobs/NAME/gpu.csv`.

```bash
set -euo pipefail
umask 077
export B=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu
export D="$B/work/EvoSomatic_unified_candidates_20261207"
export E="$B/work/EvoSomatic_Pileup"
export W=/t9k/mnt/joey/SHELL/.herdr/worktrees/EvoSomatic_Pileup-candidate-site-features
export X="$E/results/contrast-v4-20261212.PhPpm3"
export ENV_PY="$E/.venv/bin/python"
S="$PWD/scripts/evosomatic_v41"
R="$PWD/.artifacts/contrast-v4-expansion-1212"
A=$(mktemp -d "$PWD/.artifacts/v41-replay.XXXXXXXX")
id=$(date -u +%m%d%H%M%S)
args=(--data "$D" --evo "$W" --pilot "$X" --archive "$R")
"$ENV_PY" -B "$S/selection.py" "${args[@]}" --out "$A/selection.json"
bash "$S/submit.sh" "stage-$id" "$A" 2 8 0 "$ENV_PY" -B "$S/stage.py" "${args[@]}" --out "$A/bundle"
```

The roster digest is `9ae46358b9db5bd6ae196b39772ddf50d2485dcfc925c0a466f275c528614f04`. After staging, require the frozen dataset digest below. To repeat the comparison directly on the published copy, substitute its root for `$A/bundle`.

```bash
sha=a05c1c6969182a2a3dafe6a692f58de64025af8cca146fb74ebae2eae27b0659
bash "$S/submit.sh" "fit-$id" "$A" 4 24 1 "$ENV_PY" -B "$S/train.py" "$A/bundle" "$sha" "$A/fits"
git -C "$W" show 6a1aac0c660605f2e43e8f12be65007be618cea2:scripts/apply_fragment_gate.py > "$A/gate_source.py"
bash "$S/submit.sh" "gate-$id" "$A" 4 8 0 "$ENV_PY" -B "$S/gate.py" --data "$D" --selection "$A/selection.json" --gate "$A/gate_source.py" --arm all --pairs 5 --out "$A/gate"
```

The gate wrapper caps processes by requested CPUs, GiB minus one and eligible training donors. BLAS and OpenMP run single-threaded per process. Five alternating paired runs had median elapsed times 9.81 s (one worker) and 2.89 s (four) for G7 alone. All 58 VCF/index files matched frozen hashes per run, with 699,738 kept and 263,387 dropped across all chromosomes. This excludes queue time, input preparation and downstream computation. Omit `--pairs` for one replay. No caller, QC threshold, sampling, allele or label changed. Do not extrapolate this speedup to full alignment or consensus.

The release includes the frozen extraction recipes in `reproduction/extraction/` and the adapters in `reproduction/release/`. Run extraction recipes only from a fresh private directory under rnadnavar `.artifacts` as documented in `PROTOCOL.md`. Regeneration requires the archived manifests, pinned producer, source alignments and indexes on their original mounts. Consumption of verified feature parts does not. Publisher inputs and executable checks stay separate from test and benchmark scoring.

### Audit and publication commands

Use the same variables as above. Use the three publisher subdirectories (G3, G4 and SQ) from the pinned downloads with their original relative names. `public.py` authenticates all 19 files by their combined inventory. When using the release as a download cache, copy only the three subdirectories into a new private `$A/publisher/`. Staging excludes comparator-specific resources such as the Mutect2 panel of normals. Keep the original v4 directory intact.

Run each worker command below separately with the terminal and readback checks above. The paired BAM comparisons may run independently. Use a fresh work directory and unique job names. The assembly command binds the two verified BCM job directories by the same job suffix.

```bash
Q="$B/data/giab/data"
SEQ="$Q/seqc2/benchmarks/wes-ll-full-20261211"
HG="$X/cthg20-1212-0951"
PART=$(mktemp -d "$D/.v41-stage.XXXXXXXX")
for role in normal tumor; do
    bash "$S/submit.sh" "bcm-$role-$id" "$A" 2 6 0 bash "$S/verify_bcm.sh" "$Q/giab_bams" "$HG" "$A/jobs/bcm-$role-$id" "$role"
done
bash "$S/submit.sh" "public-$id" "$A" 4 12 0 "$ENV_PY" -B "$S/public.py" --seq "$SEQ" --hg "$HG" --original "$Q/seqc2/WES" --publisher "$A/publisher" --features "$R/public.json" --out "$PART/benchmarks"
bash "$S/submit.sh" "truth-$id" "$A" 2 10 0 "$ENV_PY" -B "$S/truth.py" "$PART/benchmarks"
bash "$S/submit.sh" "project-$id" "$A" 1 4 0 "$ENV_PY" -B "$S/project.py" "$PART/benchmarks"
study=$(sha256sum "$A/fits/study.json" | cut -d' ' -f1)
"$ENV_PY" -B "$S/stability.py" "$A/fits" "$study"
bash "$S/submit.sh" "assemble-$id" "$A" 2 8 0 "$ENV_PY" -B "$S/release.py" "$PART" --work "$A" --archive "$R" --bcm-pattern "bcm-{}-$id"
# After assembly, use the digest printed by the worker as the independent pin.
bash "$S/submit.sh" "verify-$id" "$A" 2 8 0 "$ENV_PY" -B "$S/release.py" "$PART" --verify "$pin"
```

After successful independent verification, promote only to a new sibling on the same filesystem with no replacement. Repeat the pinned readback at the destination. Job times and study digests can vary between runs. Keep verified manifests and prior versions. Do not automatically promote a later replay or alter an established benchmark.
