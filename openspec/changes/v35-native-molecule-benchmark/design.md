# Design

Start from every canonical called SNV in the frozen LL DNA, LL DNA+RNA
publisher evaluation and in the scoped native IL panel. Preserve
publisher truth, FP proxies, and IL indeterminate calls. Deduplicate
exact allele within a library and reuse LL DNA evidence across both
modes. Keep full per-mode denominators.

Reconstruct model-accepted pre-cap read counts. On the accepted
population, group MAPQ/BQ20 observations by read group and read name.
Call the single-fragment pattern when two native ALT reads also meet
the two-HQ-ALT rule and form one reciprocal proper pair. Keep unobserved
and ambiguous fragment counts explicit. Report the matching strict
cohort stratum separately with native tumor depth 20–39 and covered
normal depth at least 20 with zero observed normal ALT. Use the names
native ALT, published AD, and overlap-corrected ALT consistently.

Compare paired pileups on the identical BAM slice and pinned GRCh38
reference. Switch only mate-overlap handling within the pileup
comparison. Validate accepted counts against archived feature trace
sentinels and fragment counts against the established single-site
helper. Join original native DeepSomatic CNN outputs by exact alternate
allele on LL only. Report classes and joint or missing hypotheses
without treating them as truth.

All SEQC2 measurements remain evaluation-only. Report exact flagged
truth calls and proxy counts as the paired loss and observational
ceiling of a literal removal. Keep overlap between LL modes visible
and make no between-donor precision or recall claim from SEQC2.
