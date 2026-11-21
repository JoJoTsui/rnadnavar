# 15. Replay the released classifier across fixed matched-normal depth arms

**Blocked by** [14](14-check-wgs-coverage-sensitivity.md), complete.

**Status** complete

- [x] Authenticate the original IL WES panel and verify native model parity.
- [x] Rebuild only normal feature inputs with the actual IL WGS normal at full and two nested template caps across three fixed seeds.
- [x] Score the replay from the fixed checkpoint and report exact changes, evidence availability and retained truth controls.

Native baseline parity passed. Full normal substitution moved eight primary residuals away from Somatic and lost three truth controls. The unrestricted substitution failed the recall gate. [Results](/t9k/mnt/.codex/artifacts/wes-alt2/normal-depth-intervention-20261121/normal-depth-results.md).
