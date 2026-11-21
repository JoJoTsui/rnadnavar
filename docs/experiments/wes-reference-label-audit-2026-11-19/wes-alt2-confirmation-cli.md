# WES ALT2 independent confirmation handoff

`record_wes_alt2_confirmation.py` records the verdict from an approved Ticket 06
study report. Hold or inconclusive results publish `decision.json`,
`confirmation.md` and `receipt.json` with the original gate reasons and exit 2.
A scale result requires an independent panel declaration and publishes a
hash-bound `protocol.json` with exit 0. Invalid evidence or a mismatched
contract exits 1 and leaves the requested output unpublished.

~~~
python examples/seq2neo/scripts/record_wes_alt2_confirmation.py \
  --study-report /path/to/study_report.json \
  --study-report-sha256 APPROVED_STUDY_REPORT_SHA256 \
  --outdir /path/to/new-confirmation-record
~~~

For a passing report, add `--panel /path/to/panel.json --panel-sha256
APPROVED_PANEL_SHA256`. The command reads the study packet, handoff, runtime
receipt, scoring result and v2 lock by their bound digests. The pilot study
must identify the same passing treatment in DNA and DNA+RNA. The confirmation
panel chooses one such treatment and inherits the individual model, decision,
and output policy contracts for that treatment, matched control and frozen
comparator. The comparator retains its separately fitted ALT2 QUAL rule in
each modality.

## Independent panel declaration

The `wes_alt2_confirmation_panel.v1` JSON object supplies the following fields.
A file binding is `{"path":"...","sha256":"..."}`. Relative paths are resolved
against the declaring file's directory.

- `cohort_id`, `reference_build` (`GRCh38`) and `treatment`. Use a cohort ID
  distinct from the pilot and development cohorts.
- `exclusion_registry` binds a `wes_alt2_confirmation_exclusions.v1` document.
  Its `groups` map declares `training`, `development`, `pilot`, and
  `external_exploratory`, each with arrays `sample_ids`, `donors`,
  `cell_lines` and `replicate_groups`. Use canonical IDs across cohorts.
  Pilot and development identity manifests from the biological-identity
  scoring lock also participate in the overlap check. HCC1395 WES is
  development evidence. External exploratory WES remains outside confirmation.
- `subjects` is a list of exact `sample_id`, `donor`, `cell_line`,
  `replicate_group`, and `role: confirmation` entries. Declare a donor or
  cell line and use null for an unavailable identity. Supply an `assay` map
  with a `name` and assay conditions, including the capture protocol,
  sequencing platform, and RNA protocol when applicable. Each subject supplies
  `callable_bed`, `truth_vcf`, `alt2_evidence`, and `denominators` bindings.
  `alt2_evidence` uses `candidate_vcf.wes_alt2_evidence.v1` and the frozen
  pilot method. Its bound CSV includes `CHROM,POS,REF,ALT,tumor_dna_alt_count`
  for each eligible SNV, with explicit observed-zero rows.
- Each `denominators` file uses `wes_alt2_confirmation_denominators.v1` and
  supplies the matching `sample_id`, `reference_build`,
  `model_independent: true`, `membership_fixed_before_normalization: true`,
  `callable_bases`, an `inputs` map from
  `callable_bed`, `truth_vcf`, `alt2_evidence`, `reference`, and
  `reference_fai` to their SHA-256 digests, and an `eligible_truth` map
  with the same truth counts for `dna` and `dna-rna`. The reference and
  FAI digests come from the pilot scoring lock. Use merged, ordered, 0-based
  half-open intervals for the BED. The program verifies their lengths and
  bounds. Truth counts cover `ALT2`, `SNV`, and all protected strata,
  including truths missed by all queries. Supply a canonical, PASS,
  biallelic SNV and indel truth VCF after freezing territory membership.
  The script independently tallies the truth VCF and its exact ALT evidence.
  A metadata-only pilot FASTA binding is checked against the recorded file
  metadata and then hashed once for this protocol. Variant scoring requires
  a separate release.
- `recall_margin` supplies preregistered absolute fractional recall-loss
  limits for `ALT2` and `SNV`, plus a `rationale` based on the eligible
  truth population. `protected_strata` names and defines `INDEL`,
  `low_vaf_snv`, and any additional protected groups. Supply
  `low_vaf_snv_policy.info_field` (the truth VAF INFO field with fractional
  values) and `low_vaf_snv_policy.upper_exclusive`. For other protected
  groups use comma-separated names in truth `INFO/WES_ALT2_STRATA`.
- `uncertainty` declares `confidence`, `replicates`, and `seed` for
  the paired donor or cell-line cluster bootstrap. Shared cell-line names
  use the same declared donor where one is known. Replicate groups must
  resolve to one biological owner. `power_limits` explains
  remaining limitations of the panel. The protocol reports the count and
  recall resolution for one truth allele and the integer net-loss allowance
  in each primary stratum. These quantities express denominator granularity.
  A single independent cluster can provide descriptive pairs. Its
  uncertainty gate remains inconclusive.

The locked evaluation uses sample-level allele-equivalent matching, full
original-REF-span callable membership before normalization, and exact
tumor-DNA ALT2 evidence. Report paired gains and losses, primary and
protected recall, ALT2 FP burden per callable megabase, and uncertainty
separately in both modalities. Preserve the same treatment across both.

The `wes_alt2_confirmation_receipt.v1` receipt binds the upstream inputs and
the SHA-256 of each output. It keeps `confirmation_scoring_approved: false`.
Advancing the protocol requires separate full-cohort build and merge,
full-cohort training, and independent panel scoring releases as applicable.
