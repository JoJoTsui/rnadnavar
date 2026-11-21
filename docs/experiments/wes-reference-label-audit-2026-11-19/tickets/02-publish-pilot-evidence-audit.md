# 02 — Publish the pilot evidence audit and eligible training views

**What to build**

Produce an auditable admission report and distinguish supported low-ALT
positives, admitted weak negatives, and unresolved candidates.

**Blocked by**

[01](01-replay-feasibility-inventory.md).

**Status**

implementation verified; affirmative evidence release pending

## Acceptance criteria

- [ ] Freeze P0.3 evidence sources, admission criteria, sampling strata,
  and review procedure before adjudication.
- [ ] Record affirmative evidence by canonical allele for each admitted
  negative. Keep screening-only and ambiguous rows available for the audit.
- [ ] Verify independent support and assay/depth match for low-ALT
  positives. Report selected and near-miss audit outcomes and sampling
  probabilities. Require zero known-positive collisions and exclude
  development/confirmation and replicate leakage.
- [ ] Report qualifying rows and depth coverage by project and sample.
  If positive yield is insufficient, first consider one additional
  training-eligible WES sample and measure incremental coverage before
  further expansion. Keep any external WES view exploratory only.
- [ ] Demonstrate fail-closed behavior on unavailable evidence or a
  conflicting label. Publish receipts with versioned counts and hashes.

## Running the diagnostic audit

Freeze a `wes_alt2_evidence_policy.v1` JSON document before producing the
review plan. The policy contains the Ticket 01 `inventory_receipt_sha256`,
`run_class` (`pilot` or `fixture`), and the `review_procedure`.

- `sampling.seed` fixes the hash ranking. `sampling.per_sample_depth` sets a
  quota for each of `negative_selected`, `negative_near_miss`,
  `positive_selected`, and `positive_near_miss`. The CLI samples within
  each sample, precap depth band, and population. It records the number
  drawn divided by the population size as the inclusion probability.
- `rules` specifies `negative_confidence`, `min_positive_tumor_alt`,
  `min_positive_normal_depth`, `min_positive_rows` and the allowed
  `artifact_rules`. The positive-row target reports coverage shortfall.
  The exposure gate and matched-arm schedule belong to Ticket 03.
- `bindings` declares `identities`, `anchors`, `known_positives` and
  `positive_nominations`. Each points to a JSON document by `path` and
  `sha256`. Paths resolve relative to the policy. A `null` binding records
  an unavailable input and prevents admissions. The split binding must cover
  the declared development and confirmation identities, including replicate
  groups. Every sample in the inventory-bound reserved pool must have a
  `held_out` identity with a development or confirmation split. Missing or
  misclassified reserved identities prevent admissions. The CLI reports additional samples as requiring incremental release
  and keeps external samples exploratory.
- `sources` maps each source ID to `path`, `sha256` and `kind`. The
  `wes_alt2_evidence_source.v1` document carries `source_id`, `kind`,
  `reference_fasta_sha256`, `method` and exact-allele `rows`. The review
  procedure must establish independence for an independent source.

Binding documents use these schemas.

| Schema | Data |
|---|---|
| `wes_alt2_sample_identities.v1` | `samples` with `sample_id`, `project_id`, `patient_id`, `replicate_group`, `split`, `sample_scope` and `assay` |
| `wes_alt2_exact_alleles.v1` | `reference_fasta_sha256` and `keys` for anchors or known positives |
| `wes_alt2_positive_nominations.v1` | `reference_fasta_sha256` and `rows` with `key`, `precap_td_depth` and `precap_td_alt` |

Each `key` is `[sample_id, CHROM, POS, REF, ALT]` with integer 1-based
VCF POS. A positive nomination requires an exact ALT2 production candidate,
a precap ALT2 determination, independent Somatic support, and an admitted
negative in the same assay and precap depth band. Each assessed source row
supplies the applicable observation.

| Source kind | Observation |
|---|---|
| `alignment_artifact` | A frozen `rule_id`, at least two distinct `replicates`, and an `observation` |
| `independent_tumor` | `tumor_depth` and `tumor_alt`, with zero ALT and sufficient depth at the screened VAF |
| `independent_somatic` | `classification`, `tumor_depth`, `tumor_alt`, `normal_depth` and `normal_alt` |

Use `status: assessed` for a measured observation or retain an unavailable,
ambiguous, or conflicting status. Store the reference identity and method in
the bound evidence source. Prepare exact candidate, anchor and known-positive
sets from the released sources before review.

```bash
python3 examples/seq2neo/scripts/audit_wes_alt2_evidence.py \
  --inventory-dir "$INVENTORY_DIR" \
  --policy "$POLICY" \
  --outdir "$NEW_PLAN_DIR"
```

Adjudication uses the same inputs, a fresh output directory, and
`--plan "$NEW_PLAN_DIR/review_plan.json" --review "$REVIEW_JSON"`.
The `wes_alt2_evidence_review.v1` JSON file carries `plan_sha256` and
`entries` containing `key`, `reviewer` and `source_ids`. List every bound
observation for each reviewed allele. The plan validates sample selection
and freezes inclusion probabilities before adjudicating any label.

`evidence_audit.tsv.gz` retains selected, near-miss and unresolved rows.
`review_outcome` records the evidence assessment for sampled and reviewed
rows even when an independent admission exclusion applies.
`weak_negatives.tsv.gz` and `independent_positives.tsv.gz` contain only
admitted rows. `summary.json` records depth, project, sample and disposition
counts. `receipt.json` binds the policy, inventory, review, row counts and
hashes of published outputs. The receipt always records
`training_approved: false`. Fixture outputs use `run_class: fixture`.

No affirmative independent review was supplied for the released five-sample
inventory. A no-review diagnostic published 113,417 audit rows and empty
admission views. Source selection, independent adjudication, and any
additional-sample coverage measurement remain pending.

## Prepare a paired observation packet

Run the exploratory packet exporter against a SHA-bound WES ALT2 inventory
receipt and an indexed reference FASTA. Pair declarations use schema
`wes_alt2_review_pairs.v1`, with a `pairs` array. Each item declares
`sample_id`, `alternate_sample_id`, `source_tumor`, `alternate_tumor`,
and `alternate_normal`. Supply a distinct indexed BAM file for each role
that matches the corresponding DNA alignment in the SHA-bound training
pool. Source and alternate must both belong to the released training pool
and be absent from the reserved pool.
Relative BAM paths resolve from the pair manifest's directory.

```bash
python examples/seq2neo/scripts/prepare_wes_alt2_review_packet.py \
  --inventory-dir "$INVENTORY" --pairs "$PAIRS" \
  --reference "$GRCH38_FASTA" --outdir "$PACKET"
```

The exporter samples up to 24 primary, exact candidate/precap ALT2 alleles
per source sample and depth band by default. Set `--per-depth` and `--seed`
to reproduce a declared sampling policy. It counts canonical A/C/G/T
observations using minimum mapping and base quality 20, BAQ, mate-overlap
correction, and the standard index-backed interval scan. It retains
measured zero ALT, missing pileup, and pileup with no usable bases as
separate observations. The reported 95% depth is the depth needed for
95% probability of seeing at least one ALT at the declared precap VAF
under a binomial model.

The receipt gives the selected and available counts, distinct observation
counts, SHA-256 bindings for the reference, indexes, sampled BAM slices and
generated table, the samtools version, and any samtools stderr for each
command. The original alignment identity and index modification time are
recorded using filesystem metadata. Each observation retains the exact
allele and the requirement to establish specimen linkage and obtain
independent review before admission. Use the primary audit policy to
adjudicate labels.
