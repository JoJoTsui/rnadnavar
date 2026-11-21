# Matched-normal evidence diagnostic

The support-only cutoff missed the primary target because it removed calls below the fixed corrected ALT2 stratum. Test whether independent matched-normal observations distinguish false calls within that stratum before committing to a new training recipe.

| Decision | Resolution |
| --- | --- |
| Evaluation boundary | Replay the same two final-VCF attempts and fixed corrected tumor evidence on archived HCC1395. Use the union of exact corrected ALT2 truth and query alleles. A truth allele missed by both models stays in the denominator. |
| Normal evidence | Count exact ALT and A/C/G/T depth with the existing Q20/MQ20, BAQ and overlap-corrected read policy on the protocol normal BAM. Preserve absent coverage as unknown and check the reference allele. Do not treat unknown evidence as normal reference. |
| Contrast | Predeclare normal ALT at least two and usable normal depth at least 20, then report the counterfactual effect on SNV and corrected ALT2 TP, FP and FN in each modality. The comparison tests enrichment and recall cost. It cannot fit an independent comparator. |
| Release | This is an archived development result. Label review, disjoint callable DNA truth with matched RNA and the exact training qualification remain separate inputs. No formal gate or production filter changes. |
