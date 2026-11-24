# Design

Reuse the opt-in zero-initialized FragmentPositionModel from the
optimization checkout. Recount native tumor fragment summaries
with the existing MQ/BQ20 rule and exact observed RG/query identity.
Use the unchanged historical training bank of 62 views, the 38 held
technical views and the fixed protected 129-view SEQC2 LL/IL panel.
Reconstruct transient tumor draws with the archived seeds where
required and reconcile original native tensors and scores. Use the
unchanged tumor alignment for all normal-only technical draws.

For the matched read-count control, preserve usable tumor reads,
ALT reads and availability, and mask the other three fragment
fields. The fragment treatment sees all five fields. Keep the feature
extractor and final classifier frozen. Verify bit-equality at zero
projection for both inputs. Fit only the same-size projection for
20 full-batch SGD steps at learning rate 0.001 with the existing
donor-balanced weak targets and no teacher anchor. Keep the objective
identical. Preserve original tensors and ignore missing observations.

Use fixed argmax. Promote only if the exact branch improves held
Germline miscalls over both controls and retains every baseline Somatic
call in the historical cohort and protected LL/IL panels. These are
pilot metrics from selected inputs. Keep all evaluation data out of
fitting and threshold selection. Run no FD or HG008.
