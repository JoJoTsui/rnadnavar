# Evidence-backed supplement labels

## Problem Statement

The verified tensors contain candidate alleles. Most candidates have no original training class. The supplement needs exact-allele targets with auditable provenance.

## Solution

Start with genotype-grade matched-normal observations corroborated by an exact population allele. Join to the existing GRCh38 candidate, training split, and frozen-novelty receipts. Preserve archived Somatic calls and publish a pilot class ledger with abstention reasons. An independent audit controls training release.

## User Stories

1. As a dataset curator, I want repeatable exact-allele labels so I can attach them to the existing tensors.
2. As a model trainer, I want the frozen labels and held-out splits preserved so I can measure the effect of adding the supplement.
3. As an auditor, I want counts and sources per allele kind and donor so I can reproduce admission and identify unsupported strata.

## Implementation Decisions

Use strict nonnegative integer REF, ALT and depth counts. Require normal depth >=20, normal REF and ALT >=8 each, normal ALT balance 30–70%, other plus ambiguous <=10%, ALT on both normal read orientations, tumor ALT >=2, and exact population AF >=0.001 and <=1. Use the same arithmetic for SNV and spanning haplotype evidence. The upstream adapter verifies index provenance, donor identity, tissue linkage, exact population annotation, and protected positives. Use the existing admission resolver after those gates. Keep group-level contamination or mosaicism conflicts explicit and masked. Keep the independent audit and production coverage gate.

## Testing Decisions

Probe the exact predicate boundary, malformed observations, missing directions, contamination conflicts, and precedence of archived Somatic. Exercise exact allele and sample membership on real evidence. Use protected control audit data only for evaluation.

## Out of Scope

Reference from same-library zero ALT, Somatic from a single caller, unreviewed indel placements, and production training without the existing audit.
