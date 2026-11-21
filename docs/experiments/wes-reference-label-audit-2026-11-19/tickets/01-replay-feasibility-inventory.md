# 01 — Replay the five-sample feasibility inventory

**What to build**

Replay the frozen v3.5 screen and join the existing production candidate
streams to exact sample-allele keys. Produce a reviewable inventory.

**Blocked by**

None.

**Status**

implemented and verified

## Acceptance criteria

- [x] Bind the five trial samples, training split, GRCh38 reference, policy,
  and input hashes. Verify the declared sample and allele namespaces.
- [x] Reproduce 89,702 screened rows and 3,859 exact candidate matches with
  two tumor ALT reads in both evidence sources, including 214 below DP 20.
- [x] Provide per-sample, project and depth counts for exact matches, ALT
  discordance and known misses. Preserve unknown membership for 4060/4072.
- [x] Publish canonical keys and summary counts with a reconciliation receipt
  in a fresh output root. Test alternate alleles at the same position and
  missing candidate streams.

## Running the replay

From the repository root, pass the released trial directory and the
cohort63 model-review directory containing both sample-pool manifests.

```bash
python3 examples/seq2neo/scripts/replay_wes_alt2_inventory.py \
  --trial-root "$TRIAL_ROOT" \
  --release-root "$MODEL_REVIEW_ROOT" \
  --outdir "$NEW_REPLAY_DIR"
```

The default input manifest pins the five precap exports, the three candidate
streams, the candidate provenance, and both sample-pool manifests. The
receipt records the GRCh38 FASTA digest declared in the published candidate
provenance and the hashes of the consumed exports. The CLI checks sample
identity, canonical SNV alleles, and 1-based coordinates in the exports
before the join. It checks the published primary reconciliation before
publishing the output directory.

| Output | Contents |
|---|---|
| inventory.tsv.gz | Primary screened alleles on chr2–chr20 with precap and candidate evidence |
| normal_uninformative.tsv.gz | Separate view for normal DP 1–19 and zero normal ALT |
| summary.json | Counts by sample, project and precap depth band for each view |
| receipt.json | Reconciled counts, policies, environment, input and output hashes |

The TSV key is `(sample_id, CHROM, POS, REF, ALT)` with 1-based VCF POS.
`candidate_membership` is `exact_match`, `known_miss`, or `unknown`.
`alt_agreement` is `both_alt2`, `discordant`, or `unmeasured`. An exact
match preserves the production tumor ALT count in `candidate_td_alt`.
The candidate streams for 4060 and 4072 are unmeasured. `admission`
is `unassessed` throughout and carries forward to the evidence audit.

The published interim sensitivity calculation included some rows with
zero normal depth under the source tier `normal_uninformative`.
The pilot sensitivity export follows the v3.5 DP 1–19 definition.
