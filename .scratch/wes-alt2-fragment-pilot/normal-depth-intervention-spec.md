# Matched-normal depth intervention on the released EvoSomatic checkpoint

## Purpose

Test dependence of model scores on actual matched-normal evidence. The previous native residual review found same-donor WGS normal ALT support for 10 of 13 higher-support false positives, usually at loci with shallow saved WES normal input.

## Implementation and acceptance

- Bind the frozen 49-site plan, original sealed native features and predictions, published checkpoint, source code identities, reference, and verified IL WES and IL WGS normal inputs.
- Use the production feature encoder to rebuild original normal, alternate full normal and nested sparse normal from unchanged reference and candidate identities. Read records at indexed candidate windows. Keep complete templates together with deterministic read-group and query-name ranking. The two sparse levels share the same underlying library and seed ordering. Keep the original tumor, RNA, reference, and site arrays exactly unchanged.
- Compare the archived baseline using raw logit argmax with the same model weights and source closure. Require exact classes and absolute logit parity within 0.0001 in a native replay. Verify encoded native inputs against archived feature arrays or report a technical mismatch and stop interpreted comparisons. Record normal preprocessing visibility, depths, ALT counts, and selected template depth.
- Report exact flips by site and arm, losses among matched truth controls, and support and margin distributions. Keep three sparse seeds paired and distinct and treat seeds as repeated measurements. Site counts are conditional and technical results on one donor.
- Exercise normal-only invariants and deterministic nested template selection in focused behavioral tests. Run the 49-site study using the published encoder and the Herdr EvoSomatic optimization checkout for model execution.

## Out of scope

Training, threshold fitting, independent clinical calibration, new truth labels, and production filtering.
