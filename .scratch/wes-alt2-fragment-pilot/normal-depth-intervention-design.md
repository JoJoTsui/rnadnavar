# Fixed-model matched-normal depth intervention

| Question | Decision |
| --- | --- |
| What can change the call? | The checkpoint can only respond to evidence present in its input. The next test perturbs the normal input while holding the tumor, candidate and model fixed. |
| How do we distinguish depth from a library change? | Replay the archived native WES tensors and reconstruct the native model input. Replace the normal with the verified SEQC2 IL WGS normal. Independently thin that same WGS normal by template to 8 and 20 candidate-window template groups, with three fixed seeds and nested subsets. The within-WGS contrast controls the source library. |
| Which sites? | Reuse all 49 frozen native residual and matched truth-control alleles. Primary population is the 13 corrected tumor ALT>2 residuals and 26 controls. The remaining ten are descriptive. |
| Which measurements? | Preserve original checkpoint and raw decision policy. Require native clone parity, unchanged non-normal model input fields, complete per-arm evidence and exact paired class/margin changes. Report actual usable normal depth alongside input template caps. A template cap does not guarantee that all selected templates cover the allele. |
| How do results steer work? | A within-library loss or restoration of model discrimination supports a normal observability mechanism. If performance shifts only between WES and WGS, library context remains a competing cause. Control losses temper the intervention even when false positives drop. |
| What follows for model design? | Design separate observability and positive normal-evidence inputs. Evaluate grouped retention and perturbations before independently callable assay validation. Keep truth labels, score cutoffs and production behavior frozen. |
