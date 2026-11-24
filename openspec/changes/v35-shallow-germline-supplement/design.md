# Design

Replay the 18 already supported cohort controls and all archived normal
draws. Verify exact tumor input invariance and archived classes. The
training profile uses only fixed-seed whole-fragment draws at actual
pre-cap normal depth 1–19. The weak Germline target comes from the
original full-evidence control, irrespective of the reduced-input model
score. Preserve default supervised and biological targets as null and
export per-fold opt-in targets. Keep unchanged and zero-read views
outside fit. Treat repeated draws as one locus for total loss weighting.

Assign nine donors to three folds by SHA-256 ordering with seed 19867 and
round-robin placement. Each fold uses six donors for fit and three for
evaluation. Remove any held normalized allele from the fold fit data.
Use only unlabeled cohort rows from fit donors, excluding all 18 source
alleles, as teacher-logit anchors. The training loss is weighted Germline
cross-entropy plus 0.5 times centered-logit MSE on those anchors. Update
only a copy of the final three-class linear layer for 20 full-batch SGD
steps at learning rate 0.001. The frozen checkpoint is the paired control.

Compare Somatic burden and restoration to Germline across held-out
draws and distinct loci. Report unaffected unchanged cases separately.
Score each fitted head on the same protected SEQC2 observations and
draws with fixed argmax. Any protected paired Somatic loss fails the
pilot promotion gate. Neither evaluation panel is used for tuning.
The experiment measures conditional behavior. Broad WES recall and
FP reduction require a separate truth-bounded benchmark.
