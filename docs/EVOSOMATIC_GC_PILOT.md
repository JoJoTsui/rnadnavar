# Two-donor gastric cancer pilot

RNA-V4-SPLIT-1212 and RNA-V4-BIAS-1212 · GRCh38 · 2026-12-13

Keep the [v4.1 release](EVOSOMATIC_V41.md) frozen at 29 training donors, seven validation donors and two historical test donors. Keep the 13 confirmation groups sealed. This opt-in path nominates two new training candidates. No other GC donor enters alignment, QC, fitting or evaluation. Never fill a failed slot from the reserve.

## Evidence and limits

The two ENA project tables lack a shared patient key. Each [GEO file name](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122401/suppl/filelist.txt) instead binds an RNA GSM to a lab alias. The [GEO sample titles](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122401/soft/GSE122401_family.soft.gz) pair the tumor and adjacent tissue by donor. Require all 320 filenames, 160 unique links to both projects, consistent RNA titles, DNA sample/library/experiment aliases, tissue suffixes and two tissues per donor. The lab numbers can differ within a pair. Adjacent RNA links the normal WES alias. It supplies no normal reads.

Of 80 linked donors, 47 have exactly two correctly named mates at the listed sizes for each of normal DNA, tumor DNA and tumor RNA. The other 33 fail at least one assay requirement. The private roster records why. Rank eligible donors by SHA-256 of `rnadnavar-gc-1213-v1/<GEO donor token>`. Freeze positions 1–2 for the pilot, 3–20 unused, 21–30 reserved for potential calibration and 31–47 for potential evaluation. These last two groups have no verified truth or sequence identity. Keep their outcomes closed. A verified source link alone does not establish exposure history or independent truth.

The original pilot used the following private directories.

* `/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_gc_two_20261213/source-v1/` holds ten files plus `SHA256SUMS`. Its SHA-256 is `26a4f76477cebd72ed4f21a4658c8a426ea296a426c3293d4e86f4a05bce1f68`. Read `manifest.json` first. This is a source checkpoint with no training inputs.
* The sibling `raw/inputs.json` binds all 12 original FASTQs, totaling 55,573,359,587 bytes, to publisher MD5 and locally measured SHA-256 via `roster.json`. The roster digest is `4e2c78424e2523a29fd00f04340e1e3fef61fba8eb7bd80991e6d104dddac8e9`. The input receipt digest is `b6f120cfc75df2bb5cd0bdc09b0e9a9ee38dae2d5644e971cd0fe784620a6f7d`. The launch checksum list digest is `998000b4a0607ad91664c2e8f5004460606ace587a26c3337201eba788e9fffc`.
* `dna-check/identity.json` has SHA-256 `5a5ebef726bc6a633ce95adcd3d8ed5ebd10a3b27219dbc864173f75c35076cf`. The historical tumor and normal WES pairs passed against the 36 development controls and each other. Correlations in the closest comparisons were 0.9344 and 0.9682, with margins 0.4627 and 0.4689. Each comparison used at least 770 callable sites. The archived BQSR BAMs describe the same donors.
* The sibling `audit-v1/` holds six files plus `SHA256SUMS`, pinned by `459d663de3be14c54819d09b8bfec6e061f8a18310b8296e1ba78e461fbdc8a3`. Both RNA prefixes had 12,000,000 pairs. RNA correlations to the matched DNA normals were 0.9318 and 0.9588, with margins 0.4729 and 0.4879 over the closest unrelated normals. Minimum shared site counts were 844 and 634 across 37 comparisons each. The `rna_screen` scope cannot substitute for `matched_triplet`.
* `.artifacts/gc-two-1213/jobs/` in the original checkout holds worker records. Never commit the private files. Check terminal job status, exit code, `done`, data counts and independently pinned checksums before accepting each result.

### Full alignments

Both donors passed on the six full mapped BAMs. The sibling `triplets-v1/` has four verified files and a checksum list with SHA-256 `87e15bfb44b858fcf5fcce3dbf84ec917294855ea63c6e989edeeb157ff10bf7`. The identity digest is `0ff35810ce6a7671ca19b70822e7de9c9d7b9e27358a59b3ac4dd1eee884f450`. The NPZ files are identity panels only.

| Pilot alias | New vs archived normal | Tumor DNA vs normal | Tumor RNA vs normal | Minimum shared RNA sites |
|---|---:|---:|---:|---:|
| GC01 | 0.9993 | 0.9303 | 0.9389 | 1,433 |
| GC02 | 0.9982 | 0.9661 | 0.9658 | 792 |

Each check required 37 comparisons and retained the pair with the smallest margin. The minimum margin was 0.4484. None of the six BAM digests matched any of the 108 development BAMs. None of the 26 distinct study, sample, experiment or run accessions from the six selected ENA rows occurred in the authenticated 58-row identity ledger, which recorded 263 runs. The 13-group reservation and calibration hold remained in force. This metadata comparison cannot exclude unrecorded aliases. No sealed genotype or outcome was inspected.

## Replay

Use the shared variables `B`, `D`, `E`, `W`, `X`, `ENV_PY`, `S` and `id` from the [v4.1 replay](EVOSOMATIC_V41.md) in the original checkout. Use fresh private outputs. The shared launcher performs a server dry run and returns after submission. Run one dependent command at a time, waiting for its upstream check. Keep alignment, counting, calling and label generation on scheduled workers.

```bash
set -euo pipefail
umask 077
G=$(mktemp -d "$PWD/.artifacts/gc-two.XXXXXXXX")
GCW=$(mktemp -d "$B/work/EvoSomatic_gc_two.XXXXXXXX")
cache="$B/work/EvoSomatic_gc_two_20261213/source-v1"
REF="$B/data/giab/data/seqc2/benchmarks/wes-ll-full-20261211/inputs/reference/Homo_sapiens_assembly38.fasta"
(cd "$cache" && printf '%s  SHA256SUMS\n' 26a4f76477cebd72ed4f21a4658c8a426ea296a426c3293d4e86f4a05bce1f68 | sha256sum -c - && sha256sum --strict --quiet -c SHA256SUMS)
mkdir "$G/pipeline" "$G/v4"
git archive 64fbe478c331f98ab87ccafecf165e8dccdf1846 main.nf nextflow.config nextflow_schema.json assets bin conf workflows subworkflows modules examples/seq2neo/seq2neo.shared.config | tar -x -C "$G/pipeline"
git -C "$W" archive 6a1aac0c660605f2e43e8f12be65007be618cea2 scripts/{select_supplement_uniform,fragment_support_qc,filter_zero_coverage_germline,apply_fragment_gate,build_unified_candidate_vcf,validate_unified_candidate_vcf}.py | tar -x -C "$G/v4" --strip-components=1
rsync -a -- "$cache/pipeline.sha256" "$cache/v4.sha256" "$G/"
"$ENV_PY" -B "$S/gc_roster.py" --dna "$cache/PRJNA505380.metadata.tsv" --rna "$cache/PRJNA508414.metadata.tsv" --publisher "$cache" --rsem "$B/data/GC/RNA" --wes-fastq "$B/data/iseq_neovar_data/fastq_files/DNA" --rna-fastq /t9k/mnt/WorkSpace/data/ngs/zhanlingmin/Data/GC/fastq_files/RNA --out "$G/roster.json"
cmp "$G/roster.json" "$cache/roster.json"
mkdir "$G/driver-v4"
(cd "$S" && sha256sum gc_flow.sh gc_prepare.py gc_inputs.py selection.py gc_quarantine.py) >"$G/driver-v4/SHA256SUMS"
rsync -a -- "$S"/{gc_flow.sh,gc_prepare.py,gc_inputs.py,selection.py,gc_quarantine.py} "$G/driver-v4/"
(cd "$G/driver-v4" && sha256sum --strict --quiet -c SHA256SUMS)
"$ENV_PY" -B "$G/driver-v4/gc_quarantine.py" stage "$G/pipeline" "$G/pilot"
flow="$G/driver-v4/gc_flow.sh"
panel=(--roster "$G/roster.json" --base "$D/dataset_v4_1" --reference "$REF" --native "$X/ctbuild-1212-1025.native" --panel "$X/ctpanel-1212-1005/panel.tsv")
bash "$S/submit.sh" "gc-input-$id" "$G" 6 10 0 "$ENV_PY" -B "$S/gc_inputs.py" "$G/roster.json" "$GCW/raw"
bash "$S/submit.sh" "gc-dna-$id" "$G" 4 10 0 "$ENV_PY" -B "$S/gc_panel.py" "${panel[@]}" --processed-wes "$B/data/GC/WES" --out "$GCW/dna-check"
```

Use the fresh worker's printed SHA-256 of `inputs.json` as `raw_pin`. Its elapsed seconds vary. On the host with the original DeepSomatic installation, `gc_prepare.py` relocates absolute launcher paths in a private copy and verifies the original WES model and ZIP payload bytes. The original pilot used the upstream launcher's environment logging. Keep its raw logs private. New copies suppress this log statement without changing the caller invocation. Use the fresh printed SHA-256 as `launch_pin`.

```bash
"$ENV_PY" -B "$S/gc_prepare.py" "$GCW" "$G/roster.json" "$raw_pin"
bash "$S/submit.sh" "gc-pre-$id" "$G" 4 12 0 bash "$flow" "$G" "$GCW" "$launch_pin" preview
bash "$S/submit.sh" "gc-rna-$id" "$G" 8 15 0 bash "$S/gc_rna_screen.sh" "$G/roster.json" "$GCW" "$launch_pin" "$B/bio_db/hisat2/Homo_sapiens_assembly38" "${panel[@]:2}"
bash "$S/submit.sh" "gc-map-$id" "$G" 52 108 0 bash "$flow" "$G" "$GCW" "$launch_pin" preprocess
ln -s "$GCW/dna-check" "$GCW/isolate/dna-check"
bash "$S/submit.sh" "gc-match-$id" "$G" 4 10 0 "$ENV_PY" -B "$S/gc_panel.py" "${panel[@]}" --aligned "$GCW/isolate" --out "$GCW/triplets"
bash "$S/submit.sh" "gc-flow-$id" "$G" 52 192 1 bash "$flow" "$G" "$GCW" "$launch_pin" run
```

The optional HISAT2 screen uses at most the first 12 million RNA read pairs per donor. It discards non-chr2 alignments and cannot authorize handoff. Investigate any discordance before proceeding.

The CPU-first pass requests `--tools preprocessing --skip_tools multiqc` to cache upstream work without holding a GPU. The identity job can run once all six mapped BAMs and indexes are fully published. Wait for a successful CPU driver exit and a verified `matched_triplet` before resuming in the same directory with a fresh job name and unchanged launch pin.

The production run restores the complete tool list, both triplets, the original intervals, annotations, WES callers and RNA realignment. It reserves 12 GiB for the driver and schedules one DeepSomatic task at a time. The 192 GiB worker schedules six concurrent example generators for 18 shards. An optional 246 GiB worker schedules twelve. The paired Mutect2 task requests eight CPUs and 24 GiB, which controls its Java heap. The module passes no task CPU count to Mutect2. The launch wrapper checks the 766-file snapshot and records GPU utilization through the shared submitter.

The first CPU worker finished 84 tasks but a live edit to its shell wrapper caused a post-run parse error. Use a pinned copy of the launcher and leave it unchanged. The replay on `gc2-align2-1213` exited zero with 84 cached tasks and no failures. `gc2-crams1-1213` independently checked six recalibrated CRAMs, read groups, regional index queries and 12 file checksums. The `recal.sha256` digest is `6bfb185dfa1c9f1598e5e2287d9a6795ed859f5874a422c04f86ab0b6dd9ada7`.

Require all new mapped read groups and GRCh38 chr2 indexes. Check the tumor DNA, tumor RNA and original normal against the frozen 10,850-site panel. At least 50 shared sites, correlation at least 0.5 and a margin of at least 0.1 over every other normal are required in each comparison. Missing RNA or a tie quarantines the candidate. No controls come from test or confirmation.

### Repeated RNA alleles

The first full run, `gc2-flow1-1213`, stopped in consensus after all 12 first-round caller VCFs had normalized. Of 125 excess DeepSomatic RNA records, all 125 differed from the first observation in sample fields and 57 had different FILTER values. The ten other VCFs had no duplicates. The original aggregate audit is `gc2-repeated1-1214/audit.json` under the private jobs directory, SHA-256 `9c1930adddd93c8f2621033ea4b8270054114265ad3d7ff69dc81a59442c67a0`.

The pilot uses a separate copy of the pinned normalization module. At each repeated chromosome, position, REF and ALT in DeepSomatic RNA, it sets aside **every** copy before indexing and consensus. Other alleles at the same position remain unchanged. Both RNA rounds keep the original compressed file in each task's `source/` directory and the excluded rows in a separate TSV. The handoff checks both digests and the published VCF against the successful trace. The review bundle lists all disputed alleles in `GC0*.unresolved.tsv` and counts any overlap with other evidence. Treat these sites as unresolved even when another source supplies a label. Preserve the primary record and never infer a negative from the missing RNA vote.

The original `output/` remains intact. The separate `isolate/output/` run reused 179 cached tasks. Its first RNA round excluded 124 of 535,985 rows for GC01 and 125 of 542,437 rows for GC02. Each donor had 62 distinct repeated alleles. A preliminary launch exited before Nextflow when the GPU monitor had only written its header. The pinned driver now waits for its first sample. Driver and pilot workflow checksum lists have SHA-256 `0346cc35bd0757a23ba1b02663f6429807183281fbdbb2d3a80f8fb6c87f8eaa` and `a462dac324a73821c836041fae5ebb41604f95a99c6b6d7043ba863afe768079`.

## Generate review candidates

Run the following on a worker with the project Python environment, PyArrow, pysam, bcftools, samtools, bgzip, tabix and prlimit. Use the printed triplet and handoff digests for `match_pin` and `handoff_pin`. The handoff uses at most two workers with 16 GiB each and an 8 GiB reserve. Set `JOB_CPUS` and `JOB_GIB` from the actual worker allocation. Preserve the original six caller VCFs and realigned rescue per donor.

```bash
review="$GCW/handoff"
cohort="$PWD/examples/seq2neo/scripts"
# Set trace to the successful full-run execution_trace_*.txt in isolate/output/pipeline_info.
"$ENV_PY" -B "$S/gc_handoff.py" --roster "$G/roster.json" --reference "$REF" --root "$GCW" --trace "$trace" --identity "$GCW/triplets/identity.json" --pin "$match_pin" --out "$review"
.venv/bin/python -B "$cohort/run_refined_cohort.py" --config "$review/pilot.json" --pilot --execute
.venv/bin/python -B "$cohort/review_three_class_pilot.py" --config "$review/pilot.json" --outdir "$review/review"
.venv/bin/python -B "$S/gc_labels.py" --source "$review" --pin "$handoff_pin" --archive "$G/v4" --out "$GCW/candidates-v1"
```

The independent allele-union replay must pass. The original three-class export and handoff selection keep primary labels and remove explicit conflicts. Unresolved primary rows are counted separately. The supplementary branch reuses the archived DNA-only selector, 8,494 SNV cap per stratum, G4/G5 depth checks, G3 matched-normal coverage at MAPQ 10 and G7 exclusion at two ALT fragments. Two implementation corrections make this a separate candidate version.

1. Project each caller onto its explicit tumor sample before selection. The archived selector takes the first sample. In all 29 historical training donors Mutect2 and Strelka put normal first. Strelka lacks AD in those headers. DeepSomatic has one tumor column.
2. Convert the first and last one-based VCF positions to the zero-based half-open pileup range. Only the private copy changes. Its SHA-256 is `e62dbd8d11affa5de715cb1528994f9eee14647ecffa2247bc2687c782fee804`. Single-base pileups cannot measure indel support reliably. Record the affected non-SNV Reference count separately.

Read `candidates.json`, the source and fragment audits, and the indexed `review_union/` only after the checksum list passes destination readback. Require zero conflicts, two structural passes, exact supplement nesting, total matched-normal exclusions and complete fragment evidence for each candidate. All outputs are for review. No candidate is independent truth. Neither lack of support nor G7 exclusion creates a negative. Require orthogonal review, template-level evidence, normal callability, stratum and uncertainty before using any new hard negative.

## Historical sensitivity checks

Use the original training manifest at `$B/pipeline/rnadnavar-results/examples/seq2neo/output_three_class_v2_20260919/handoff_review_20260921/cohort63.review.tsv` as `H`. Both commands bind the v4.1 training allocation and limit data access to 4060.

```bash
bash "$S/submit.sh" "gc-col-$id" "$G" 2 10 0 "$ENV_PY" -B "$S/gc_columns.py" --data "$D" --manifest "$H" --selector "$G/v4/select_supplement_uniform.py" --out "$G/jobs/gc-col-$id"
bash "$S/submit.sh" "gc-g7-$id" "$G" 2 5 0 "$ENV_PY" -B "$S/gc_recount.py" --data "$D" --manifest "$H" --archive "$G/v4" --out "$G/jobs/gc-g7-$id"
GC_ARCHIVE="$G/v4" .venv/bin/python -B -m pytest tests/test_gc_pilot.py tests/test_gc_candidates.py -q
```

The column audit reproduced all 137,869 uncapped and 27,421 sampled supplementary alleles. Explicit tumor selection removed 16 Reference candidates and added 125 before capping. Five of the 6,242 historical final supplementary Reference sites lay outside the new pool. These numbers describe selection differences. They cannot explain the previously identified primary-review false positives. The report is `gc2-columns1-1213/columns.json`, SHA-256 `89d3ecb6e5002cf71ebb09c0f347697038305e5b246a53cbb18502912732b304`.

The published index predates its verified 3,759,527,868-byte BAM. The original index and a fresh private index gave identical 23,247-row corrected tables. Their uncompressed SHA-256 is `41332b8cc2c75726fcf5f05f5c1bad3c39570a1b092c7a6c3daf3966eafd9cd1`. The archived and corrected counts agree at every position away from a block start. The report with the fresh index is `gc2-recount2-1213/recount.json`, SHA-256 `b1894c7afc234cf13db5442cc3fb07ced9cfd80e5b5b67e81bb97ef20c6ec8e1`.

| 4060 supplementary evidence | All contigs | Training chr2–20 |
|---|---:|---:|
| Reference before G7 | 12,242 | 10,268 |
| Reference at block starts, originally zero reads | 4,073 | 3,378 |
| Block starts with reads recovered | 4,064 | 3,371 |
| Additional SNVs meeting the original two-fragment exclusion | 2,003 | 1,660 |
| Non-SNV Reference sites requiring separate evidence | 3,618 | 3,047 |

The counts use a mapping quality floor of 10 and a base quality floor of zero. A fragment is a distinct read name. The single-base counter can treat a deletion anchor as ALT, so exclude non-SNV counts from biological conclusions. This recount changes no historical label and establishes no new truth. The column and coordinate audits are separate sensitivity analyses. Do not add their counts.

Only consider a nested training comparison after exposure and weak-label review. Use identical selection and fragment policies for the baseline and expansion arms, training chromosomes 2–20, and the same seven development donors on chromosomes 21–22. Keep labels from test, calibration, public benchmarks and sealed groups out of training. Report paired donor changes separately for DNA and DNA+RNA. A two-donor pilot cannot establish cross-cohort performance.
