# Matched-step existing-label development ablation

## Problem statement

The WES study lacks independently adjudicated supplement labels and an independent paired WES/RNA comparator. A bounded controlled comparison can test the existing-label loss hypothesis with already available inputs.

## Solution

Run two fresh optimizer continuations from the same released checkpoint on the same four frozen batches repeated over three epochs, yielding 12 optimizer steps in each arm. The treatment adds mean CE for existing Reference examples with precap tumor DNA ALT count two. Replay both on a frozen chromosome-1 panel from different patient groups.

## User stories

1. As an operator, I want identical inputs and effort across arms so that I can attribute observed effects to the loss change.
2. As a reviewer, I want exposed treatment rows, original workflow-label denominators, exact paired changes and no decision thresholds fitted on evaluation.
3. As a study lead, I want the experiment framed as a bounded development measurement with an auditable distinction from independent WES validation.

## Implementation and verification

- Reuse the authenticated engineering checkpoint, training plan and actual EvoSomatic optimization checkout. Freeze the evaluation plan before observing model outputs and validate distinct patient groups, chromosome-1 probes, released labels, ordered semantic keys and exact shard file hashes.
- Log identical initial weights, batch/tensor hashes, per-step losses and matched stage counts. Treatment uses the ordinary Phase 2 loss plus the batch mean of per-site CE for the exact eligible Reference mask. Preserve baseline CE and all existing auxiliary terms.
- Record baseline and treatment paired predictions at the same raw argmax decision for the unchanged model configuration. Report class-2 workflow agreement in complete probe and stored ALT2 subsets, exact paired true-positive and false-positive deltas, and initial/final weight and input evidence. Keep absent positive denominators explicit. Repeat inference on the exact probe with packed RNA masking as a sensitivity check. Record the effect of masking together with the underlying RNA-read coverage.
- Freeze all workflow Somatic SNVs from each selected shard, a seeded sample of up to 192 stored-ALT2 workflow negatives per shard, and up to 64 other SNV negatives per shard. The resulting enriched panel measures conditional disagreement counts. Report the archived benchmark and any inference on a different assay separately.
- Exercise receipt and metric logic with focused tests and replay with available A40 inputs. Continue to distinguish workflow agreement from independent somatic truth and engineering validation from the live performance study.

## Out of scope

New training labels, fitting on evaluation labels, release or confirmation scoring, deployment changes and new external datasets.
