# Design

Use the existing fold-held Germline and Somatic packets. Count views and
collapse repeated draws by sample and normalized allele. Freeze the
comparison to the existing exact common support cells. Check the
depth 10–19 and one-normal-ALT stratum separately for both classes.
Count the number of genuinely shared donors and the capacity from the
broader natural Somatic census without assigning additional labels.

Measure model-visible focal tumor ALT read quality, strand support,
insert size and flanking mismatch fraction from the archived tensors.
Recount distinct ALT fragments, concordant overlapping ALT pairs, and
mixed ALT fragments using the existing MQ/BQ20 extractor on the bound
tumor sources. These are complementary read and fragment denominators.
The same germline tumor input is reused across normal draws. Use the
same-donor subset where available. Descriptive overlaps do not train a
new rule or demonstrate separation outside this selected cohort.
Keep SEQC2 out of fitting and the audit. Verify the existing model-test
handoff with its native loader.

## Test-only retained-ALT counterpart

The frozen Germline packet has no depth 10–19, one-normal-ALT
view. Use the already supported full-evidence Germline loci to
attempt the same 12-focal-fragment operation used in the positive
bridge. Retain one observed ALT-bearing fragment, use the same
fixed fragment hash, keep tumor tensors fixed, and report misses.
Verify fragment-level and native-read support. Score only against
the frozen checkpoint and compare realized cells by donor. The
constructed counterparts keep their native label at the ignore
index and provide no new training target or update.
