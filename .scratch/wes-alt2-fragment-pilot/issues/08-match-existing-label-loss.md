# 08. Compare existing-label ALT2 loss weighting on matched optimizer steps

**Blocked by** [07](07-engineering-qualification.md), qualified.

- [x] Freeze split-clean training and separate historical-test probe plans from the available cache.
- [x] Run control and treatment from identical weights, batches and seeds on the optimization checkout.
- [x] Report exposure, paired workflow-label metrics and evidence limits on the real data.

The A40 run completed with zero control false positives and no paired classification changes. The result fails the prespecified improvement criterion because the probe has no baseline FP headroom. [Run report](/t9k/mnt/.codex/artifacts/wes-alt2/existing-label-ablation-20261121.X5G85I/existing-label-ablation-results.md).
