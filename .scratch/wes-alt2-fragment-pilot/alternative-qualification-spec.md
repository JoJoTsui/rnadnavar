# Bounded WES engineering qualification specification

## Problem statement

Orthogonal label review and independent WES/RNA calibration are unavailable. The original scope can still be de-risked by testing the actual warm-start checkpoint and restart path on existing training examples in the optimization checkout.

## Solution

Run a fixed, read-only engineering workload. Publish a separate decision receipt with the workload hashes and explicit gates, and retain its execution artifacts.

## User stories

1. As an operator, I want to confirm that the real checkpoint runs on available GPU hardware and exactly resumes a bounded continuation.
2. As a reviewer, I want explicit source, batch and decision bindings so that an engineering pass cannot be reused as primary pilot approval.
3. As a study lead, I want observed runtime and failure evidence without admitting exploratory labels or inspecting protected benchmark outcomes.

## Implementation and testing

- Stage checkpoint bytes from the authenticated archived release into private scratch. Strictly load its model into the actual optimization checkout's model constructor. Initiate an engineering AdamW optimizer and record this choice.
- Select a frozen production-shaped five-batch input plan using only existing training records from checked split-clean patients and train contigs. Separate one probe batch from all optimizer steps. Keep the exact tree shard catalog, per-batch record order and collated hashes in the receipt.
- Perform four real BF16 optimizer steps, verify persistence of optimizer and random states at two, and replay the last two steps from a reload. Require finite losses and bitwise model, optimizer, losses and probe parity with the uninterrupted continuation. Confirm that parameters changed. Report measured stage timing for this harness.
- Publish a separate exploratory engineering receipt that cannot serve as an original PH3 runtime receipt or release training. Test its fail-closed behavior and run the normal qualification entry point on the real A40 and optimization code.

## Out of scope

Releasing primary training, comparing storage backends or claiming production pipeline timing, calibrating from protected truth, and using unadjudicated labels. Neither qualifying nor refuting the live scientific WES performance claim is part of this receipt.
