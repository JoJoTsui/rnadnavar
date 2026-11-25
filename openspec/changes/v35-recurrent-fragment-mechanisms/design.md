## Decisions

Compare observations at the fragment level and retain separate denominators for origins and other normals. Read chemistry can bias orientation. The orientation baseline varies by library and locus, so compare with same-library REF fragments. Nominal signature probabilities condition on each library's observed margins and remain exploratory after selection. [Oxidative damage and sequencing artifacts](https://doi.org/10.1093/nar/gks1443).

Normalize nonfocal mismatch counts by distinct Q20 aligned reference positions per fragment, excluding the focal allele. Track clipping and co-occurring substitutions separately. Local alignment context and inherited sequence can both alter this signature. Use matched actual reads with their focal base masked to test stable alternative placement. Treat clipped or insufficiently aligned reads as unassessable when the source comparison cannot be made.

Transfer a technical label to the origin only when evidence supports the mechanism in the origin reads. Preserve support-matched controls and evaluate slices separately to detect shortcut learning. [Hidden stratification](https://pmc.ncbi.nlm.nih.gov/articles/PMC7665161/).
