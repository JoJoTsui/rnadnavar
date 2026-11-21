# 10. Check model parity on the archived SEQC2 inputs

**Blocked by** [08](08-match-existing-label-loss.md), complete.

**Status** ready-for-agent

- [ ] Use frozen Round 4 occurrences representing corrected-ALT2 TP, FP and scored FN, plus ordinary controls. Preserve original batch grouping, feature arrays, checkpoint and output class order.
- [ ] Compare the Herdr optimization checkout with the archived checkpoint results. Record raw logit and Somatic probability drift alongside exact class agreement, by modality. Retain a receipt even if the technical gate fails.
- [ ] Decide whether this model path permits a larger parity check. A small pass only establishes feasibility. Publisher and exact callable evaluation parity are required before a model comparison.
