# Design

Use all archived workflow RefCall omissions in the strict native ALT2
profile after excluding held donors and exact held or protected
alleles. Keep the roster fixed across model classes and use the
existing reciprocal-mate rule on both raw and native populations.
Reproduce counts and logits through the native EvoSomatic runtime.

For rows that reach the archived index-age gate, rebuild the two
DNA indexes of the affected donor in scratch. Reproduce every
feature array and both mate evidence vectors using the new indexes.
Keep RNA absence separate from observed zero RNA ALT. Reuse the
existing weak-target rule and keep class labels ignored by default.
Report margins independently of evidence eligibility. A candidate
already confidently called Reference is an easy training control.
