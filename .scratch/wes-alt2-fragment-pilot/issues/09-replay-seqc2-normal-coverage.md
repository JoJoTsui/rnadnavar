# 09. Replay corrected ALT2 with an additional SEQC2 normal library

**Blocked by** [05](05-measure-matched-normal-alt.md) and [08](08-match-existing-label-loss.md), complete.

**Status** complete

- [x] Bind the original full-SNV and corrected-ALT2 frame and the three normal evidence tables.
- [x] Run the fresh IL recount using the established count policy.
- [x] Replay LL-only, IL fallback and FD fallback on both original callsets and preserve truth denominators.
- [x] Verify the acceptance gate, exact changed calls and same-donor limits.

Passed on both archived callsets. IL fallback removed 276 and 295 additional corrected-ALT2 FPs versus LL only, with zero lost TPs. [Results](/t9k/mnt/.codex/artifacts/wes-alt2/normal-coverage-replay-QN8Cu2ov/normal-coverage-results.md).
