# Three-class confirmation preflight

## Problem

Technical replay, a caller FILTER, and an absent ALT observation identify different facts. Use exact normalized sample–allele evidence and verified assay scope before assigning a training target.

## Decisions

- Germline requires verified same-donor constitutional genotype or genotype-grade matched-normal DNA corroboration with tissue and contamination checks.
- Reference requires callable REF evidence in both roles at a prespecified detection limit for the focal ALT, or an independently demonstrated artifact with REF support. Use full spanning haplotypes for indels.
- Somatic requires independently supported exact tumor DNA ALT and callable matched normal that excludes a constitutional genotype. Positive RNA or caller agreement can prioritize evidence review.
- Keep assay validation separate from biological confirmation. Truth data from another donor calibrates observability. Preserve the untouched benchmark and audit by donor, variant kind, and evidence route.
- The preflight counts evidence opportunities. It attaches zero targets and keeps archived Somatic exceptions protected.

## Validation

Check stable zero-ALT depth bounds, invalid counts, exact role and allele matching, distinction between technical and biological evidence, and the expected cohort denominator. Report incomplete assays and unsupported contexts explicitly.

See the [confirmation record](../../../../docs/experiments/wes-reference-label-audit-2026-11-19/three-class-confirmation.md) for results and remaining validation.

## Full experimental assignment

Where independent confirmation is unavailable and full experimental labeling is authorized, W2 may assign a pseudo-target for every staged candidate. Keep original weak targets first, record native-only or teacher-only provenance for additional rows, and bind the frozen class order, model and stage. Training-dose and confidence-masked comparisons require separate evidence of measured model effect. See [full pseudo-label methods](../../../../docs/experiments/wes-reference-label-audit-2026-11-19/full-supplement-pseudo-labels.md).
