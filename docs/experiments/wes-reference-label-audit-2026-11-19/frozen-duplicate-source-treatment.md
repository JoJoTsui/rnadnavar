# Treatment of duplicate Seq2Neo sequencing sources

The aliases in the seven pairs are alternate deposits of the same configured DNA and tumor RNA read streams. The evidence is agreement in public read hash, spot count, and base count after binding both mates in the local samplesheets. Their downstream alignments, feature values, and labels can differ. The source evidence does not compare the local files byte for byte. [DNA source audit](/t9k/mnt/.codex/artifacts/wes-alt2/v35-sibling-linkage-0GtvVars/roster-audit.json) · [RNA source audit](/t9k/mnt/.codex/artifacts/wes-alt2/v35-frozen-source-overlap-nouTclOr/rna-comparison.json).

## Frozen cache audit

Compared cached targets at the exact normalized GRCh38 allele within each of the seven shared-source alias pairs. The counts describe indexed rows and source-group alleles. They do not measure sampler exposure or checkpoint memorization.

| Frozen split | Indexed rows | Shared alleles | Same target | Conflicting targets | One-sided alleles |
| --- | ---: | ---: | ---: | ---: | ---: |
| train | 11,722,331 | 358,817 | 358,734 | 83 | 647,266 |
| valid | 525,937 | 16,486 | 16,482 | 4 | 29,556 |
| test | 1,288,502 | 37,020 | 37,009 | 11 | 70,881 |

Collapsing agreed shared train alleles removes one nominal copy per allele, equivalent to 3.06% of indexed train rows before handling conflicts or sampling. The 4096/4069 pair contributes 275,557 of 358,817 shared training alleles. Of the 83 training label conflicts, 81 involve a Somatic target in one view. Whole-alias removal would discard one-sided loci, so use an allele-level policy. [Audit summary](/t9k/mnt/.codex/artifacts/wes-alt2/v35-frozen-source-overlap-nouTclOr/summary.json) · [Pair and class counts](/t9k/mnt/.codex/artifacts/wes-alt2/v35-frozen-source-overlap-nouTclOr/overlap.json) · [Artifact checksums](/t9k/mnt/.codex/artifacts/wes-alt2/v35-frozen-source-overlap-nouTclOr/SHA256SUMS).

## Next dataset release

- Preserve the frozen cache as the archived baseline. Build any revised view from a versioned source-group map and an explicit normalized allele key.
- Use one total training weight per source group and normalized allele when labels agree. Choose a canonical eligible view by documented provenance and integrity. If multiple views are useful for processing robustness, distribute that one weight across the views.
- Mask conflicting or ambiguous targets pending label adjudication. A one-sided allele remains eligible for review because the other pipeline view may never have nominated it. Keep independently qualified one-sided loci and never impute their labels from absence.
- Apply donor and source groups before donor-held partitioning, confidence intervals, and frozen-cache novelty checks. Evaluate chromosome-held performance with a source-aware view and preserve the existing frozen scores for reproducibility.
- Compare an archived-policy baseline, a deduplication-only arm, and a deduplication-plus-supplement arm with matched data, seeds, and fit budgets outside the treatment under test. Start all arms from the same initialization that predates exposure to the cache when estimating the effect of removing duplicates. A continuation from an exposed checkpoint measures incremental effects only. Keep SEQC2 evaluation-only and report false positives at the fixed 81.46% LL SNV recall, together with subgroup recall and FP changes. [ML deduplication study](https://aclanthology.org/2022.acl-long.577/).
