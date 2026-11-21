# 04 — Build the frozen WES scoring gate

**What to build**

Replay the published benchmark and use its evaluator boundary to produce
paired recall and FP reports, including the frozen-model comparator.

**Blocked by**

None.

**Status**

ready-for-agent

## Acceptance criteria

- [ ] Bind the scoring territory, canonical allele comparison, truth
  denominators and model-independent ALT2 evidence. Include eligible
  truth alleles missed by every query and classify query FPs with frozen
  evidence.
- [ ] Reconcile published Round 4 DNA and DNA+RNA SNV totals. Report exact
  TP/FP/FN, truth alleles gained and lost, and protected strata summaries.
- [ ] Fit and select the frozen score-plus-read-evidence rule on separate
  development data and freeze its operating point before pilot scoring.
- [ ] Test and report the per-modality zero-net-loss and ALT2 FP reduction
  gates. Test the exact 20% boundary, truth-allele swaps, absent or zero-FP
  comparators, failure in one modality, and different winners by modality.
