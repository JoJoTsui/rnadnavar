# Existing-label WES ALT2 development ablation

The only available data are the released 63-sample workflow dataset, SEQC2, and HG008. The next experiment uses the released labels and measures a controlled training change. The earlier engineering qualification supplies the executable checkpoint and reader path.

| Decision | Resolution |
| --- | --- |
| Which effect? | Add one extra unit of main classification cross-entropy for each existing Reference example with stored tumor DNA ALT count exactly two. Keep optimizer, batches, step count, initialization, seeds, and all other loss terms matched. |
| Which training inputs? | Reuse the qualified ordered training batches on chromosomes 2–20, with existing released labels and no exploratory allele imports. Repeat their fixed order for three epochs, yielding 12 optimizer steps per arm. |
| Which evaluation? | Freeze raw model argmax on a deterministic chromosome-1 panel from different released patient groups, with exact same probe keys across arms. Keep every reserved patient out. Published labels are the reference for this development metric. Use packed RNA masking on the same sites as a sensitivity check and count actual RNA-read coverage separately from the cache presence flag. |
| How to read ALT2? | Use stored tumor-DNA precap ALT count two from the same feature namespace throughout. Read support may contain overlapping mates. It is a separate stratum from the earlier BAM-recounted ALT2 benchmark. |
| What decision? | Compare exact positive gains and losses at raw argmax, overall and for stored ALT2. Require a decrease in stored-ALT2 false positives with no decrease in total or ALT2 workflow-positive detections for a positive within-panel result. A proxy result informs further development. |
| What role for external reference material? | Previous SEQC2/HG008 receipts establish their assay and donor limits. Use no reference truth for training and spend no new full-reference inference on an unproven ablation. |
