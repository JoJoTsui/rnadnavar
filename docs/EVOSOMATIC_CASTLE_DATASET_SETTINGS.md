# CASTLE dataset settings, 19 December 2026

For the current DNA-only inputs, use the [CASTLE VCF inventory](EVOSOMATIC_FORMAL_INPUTS.md#castle).
The historical settings below describe
`/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/work/EvoSomatic_Datasets/model-inputs-v2`
(entry point `INDEX.json`).

## Scope and modality contract

- Four developmental lines: `H1437`, `H2009`, `HCC1937`, `HCC1954`.
- Assembly: GRCh38; regions chr2-20.
- Modalities: `tumor_dna`, `normal_dna` only. RNA is explicitly absent
  (`tumor_rna: null`, `rna_status: absent`); do not zero-fill RNA.
- Split policy: leave-one-line-out, with folds
  `H1437=0`, `H2009=1`, `HCC1937=2`, `HCC1954=3`; final fit on all four lines
  only after the protocol is frozen.
- CASTLE genome labels are provisional and have no Reference class. Review
  sites (3,708) remain excluded.

## Demo dataset (not for formal training)

The exact 1,000,000-row v2 roster is **DEMO ONLY**:

- `dataset_role: demo_only`, `formal_training_allowed: false`,
  `training_eligibility: demo_only_not_for_formal_training`.
- 250,000 candidates per line. Totals: 1,000,000 candidates, 220,247 Somatic,
  389,875 Germline, 389,878 Reference.
- Reference encoding: `reference_only_ALT_dot`; all Reference rows are
  single-base canonical REF + `ALT="."` + label 0 + one-base span. This fixed
  roster has Reference approximately equal to Germline and random dot rows, so
  it is a demo/control dataset, not the formal training population.
- Its 50 GB Phase-1 feature cache (`features/castle_dna_phase1_v2_exact`) and
  matched weights (`development/castle_dna_matched_v2_exact`) are likewise
  demo-only. Do not use any of these for formal training.
- Records: `development/castle_dna_candidates_v2_exact_manifest.json`,
  `development/castle_dna_candidates_v2_exact_summary.json`,
  `development/castle_dna_reference_rule_v1.json`.

## Formal training candidate roster (Seq2Neo-style)

The formal candidate VCF roster is
`development/castle_dna_candidates_formal_v1/`:

- Four 8-column VCFs with FILTER classes `Reference`, `Germline`, `Somatic`
  and read-supported concrete ACGT ALT alleles. No random `ALT="."` rows and
  no artificial reference indels.
- Totals: **72,342,062 candidates** = 68,209,720 Reference,
  3,912,375 Germline, 219,967 Somatic.
- Ratios: Reference/Germline **17.43x**, Reference/Somatic **310.09x**,
  Reference share **94.29%**.
- Per-line candidates: H1437 15,410,748; H2009 14,253,348;
  HCC1937 14,290,593; HCC1954 28,387,373.
- Generator settings: copied CASTLE paired candidate generator
  (`ops/castle_formal_v1/nominate`), seed `1400605801`,
  `fraction_reference_sites_to_emit = 0.0`, tumor SNV >=2 reads and >=2.9% VAF,
  tumor INDEL >=2 reads and >=5% VAF, normal non-target alt fraction <=50%,
  MAPQ >=5, base quality >=10. Labels are joined to truth by normalized exact
  allele key inside the protected callable mask; matching truth ALT receives
  Germline or Somatic, nonmatching concrete ALT in protected nonvariant
  territory receives Reference, and unresolvable/outside-mask candidates are
  Unknown and excluded from the VCFs.
- Status: candidate VCF roster complete and fully validated
  (`checks/castle_dna_candidates_formal_v1_validation.json`,
  `checks/castle_dna_candidates_formal_validate.log`, zero `ALT="."` rows).
  Formal Phase-1 feature extraction and matched weights are **pending**;
  `castle_dna_candidates_feature_extraction_status: pending_separate_extraction`,
  `negative_matching.status: pending_for_formal_roster`,
  `phase1_features.status: pending_formal_extraction`. Do not treat the demo
  feature cache or weights as formal inputs.
- In `model-inputs-v3`, the frozen formal CASTLE VCFs remain unchanged. A
  deterministic bounded VCF development sample is derived by
  `ops/prepare_castle_formal_sample_v1.py` (seed 20261220, per-line
  FILTER-class x SNV/INDEL quotas, source header and record lines copied
  verbatim) under `development/castle_formal_sample_v1/`, with manifest
  `development/castle_formal_sample_v1_manifest.json` and sampling plan
  `development/castle_formal_sampling_plan.json`. It has 100,400 rows (25,100
  per line: 80,000 Reference / 14,000 Germline / 6,400 Somatic; 90,000 SNV /
  10,400 INDEL) and is not a replacement for the frozen 72,342,062-candidate
  formal roster. Only VCFs, indexes, labels and provenance are stored.
- Under the tensor-free dataset version policy
  (`development/dataset_version_policy.json`), v5 and all future dataset
  versions contain only labels, VCFs/indexes, BAM path references and related
  provenance metadata. Feature tensors, caches, tensor-derived strata,
  matched-weight arrays, feature/extraction protocols and tensor receipts were
  removed from `model-inputs-v3`; feature designs are separate artifacts.
  `ops/verify_v3.py` and `ops/verify_dataset_artifacts.py` pass.

## DeepSomatic and Seq2Neo findings behind the settings

- DeepSomatic source at commit
  `be7ee2c6f36dd6fc6a07ed48979a6f1e82d307f7` has **no fixed
  Reference:Germline:Somatic ratio**.
- `training_random_emit_ref_sites` defaults to `0.0`; when nonzero in training
  mode it sets `fraction_reference_sites_to_emit` and emits seeded random
  `ALT="."` reference controls. Those dot rows reveal their class and are
  excluded from the main fit.
- `downsample_classes` is an optional training-only per-class sampling list.
- `CustomizedClassesVariantLabel` assigns class 0 Reference to nonmatching
  concrete-ALT candidates inside confident regions; matching truth ALT gets
  the truth class.
- Seq2Neo v4.1 train reference-dominance anchor: 5,238,059 Reference /
  1,008,017 Germline / 9,117 Somatic (Reference/Germline 5.20x,
  Reference/Somatic 574.54x, Reference share 83.74%). The formal CASTLE
  roster exceeds the Reference/Germline anchor and is Reference-dominant at
  94.29%.
- Source-bound rules and validation:
  `development/castle_dna_formal_training_rules_v1.json`,
  `checks/castle_dna_formal_training_rules.json` (15 pinned DeepSomatic source
  files).

## Verification and preservation

- `ops/verify_v2.py` passed; `sha256sum --strict -c checks/versioned.sha256`
  passed for all recorded entries.
- Frozen v1 assets under `model-inputs-v1` and legacy provisional v1 CASTLE
  artifacts remain unchanged.
