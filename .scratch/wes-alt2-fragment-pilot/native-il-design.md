# Native IL single-normal WES design

The additional IL normal reproduced the undercoverage signal on LL tumor calls. A native IL test needs native tumor evidence and the one IL normal. The existing IL recovery archive establishes candidate generation and reference territory. It contains no published-checkpoint predictions.

| Decision | Resolution |
| --- | --- |
| Baseline | Use the released Round 4 checkpoint with the original DNA candidate, feature, class and publisher contracts on the native IL tumor and normal. |
| Bounded discovery | Use every high-confidence truth SNV within the declared IL scoring territory. Add the exact corrected-ALT2 LL challenge sites that fall in that territory. Freeze sites before any native classifier inference and include all discovered alleles at the chosen coordinates. |
| Truth roles | Use published high-confidence truth for recall. Leave other publisher truth classes indeterminate when counting high-confidence-negative challenge calls. Carry truth sites that produce no exact candidate as misses. |
| Fixed intervention | On native tumor corrected ALT equal to two, remove a native Somatic call only if its IL normal has at least two ALT observations and at least 20 usable Q20/MQ20 overlap-corrected bases. Other Somatic calls and truth anchors stay in the comparison. |
| Claims | Report exact changed keys, recall and challenge-panel false positives. Discovery at most sites in the callable territory is outside the bounded probe. Conditional results are for exploring same-donor native assay behavior. |
