# Design

Compare the existing frozen model with a copy of its final classification
layer after ten full-batch SGD updates at learning rate 0.01. Freeze
the feature extractor, all other weights and the class decision. Fit
the 14 approved weak Reference controls from one donor. Use the five
controls from a different donor only for evaluation.

Replay the 315 unlabeled inference candidates and flag cohort summaries
that exclude the fit and held donors. Replay the fixed protected
SEQC2 truth panel with the saved normal draws and keep its natural and
stress arms distinct. Preserve frozen sample/allele identities and logit
parity. Precision or FP reduction at matched recall requires verified
negatives. Report prediction movement on the unlabeled cohort and
protected recall alongside the weak-control loss, without inventing
negative labels or fitting on SEQC2.
