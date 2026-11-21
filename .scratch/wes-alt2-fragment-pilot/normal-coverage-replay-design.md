# Matched-normal coverage replay on archived Round 4

| Question | Decision |
| --- | --- |
| Which result can advance the WES work now? | Test whether an additional SEQC2 normal library resolves false positives left when normal coverage is shallow. Existing cohort negatives were already far from the decision boundary and provided no FP headroom for the weighting experiment. |
| Which library supplies fresh evidence? | Use the SEQC2 IL normal library on the exact archived HCC1395 Round 4 corrected-ALT2 frame. LL is the protocol normal. FD is the previously examined technical replicate and supplies a comparison. |
| Which counterfactual? | Use the original LL flag. When LL depth is below 20 or unavailable, let IL supply the flag at depth at least 20 with at least two ALT observations. Never replace an adequately covered LL result. Keep the same alternate-library rule with FD for context. Show IL-only, FD-only and shared support among LL-unassessed sites. |
| How is measurement kept stable? | Freeze canonical exact SNVs, evaluation attempts, archived callable territory, established Q20/MQ20 overlap-corrected count method and cutoffs. Every archived TP and FN remains in the full and stratum truth denominators, including candidates absent from the stream. Apply suppression only to existing Somatic calls. |
| Which result warrants further work? | A fresh IL fallback reduces archived corrected-ALT2 FP counts in both modes with zero additional lost SNV TPs. The size of the gain and ordinary-call retention inform whether a future assay-native replay merits the cost. |
| What generalizes? | LL, FD, and IL come from one biological reference. A fallback requires an additional compatible normal library at inference. It quantifies the contribution of normal coverage to this benchmark and is a benchmark diagnostic. |
| What happens to the trained model? | Gate any further model-only experiment on production baseline parity, including the original feature representation, class decisions, publisher and evaluator. Keep existing labels and checkpoint releases frozen. |
